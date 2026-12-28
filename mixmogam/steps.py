"""HRATT in two steps: fit step 1 once, test any genotypes in step 2.

:func:`mixmogam.twostep.hratt` fits the LOCO polygenic scores (step 1) and
tests every variant of the same panel (step 2) in one call. At biobank scale
the two belong apart, as in REGENIE and LDAK-KVIK:

- :func:`hratt_step1` fits step 1 on a panel (typically the model SNPs'
  hard calls) and returns a :class:`HrattStep1`, which :meth:`HrattStep1.save`
  writes to one ``.npz`` file. What step 2 needs is small: the LOCO
  residuals (n x groups), lambda or kappa_g, and the working model.
- :func:`hratt_step2` tests any genotypes against it: other files (one per
  chromosome, say), samples in any order (step 1's are selected), hard calls
  or imputed dosages (:class:`~mixmogam.genotypes.Dosages`), read in blocks
  of bounded memory, for several traits at once, writing results as it goes.

Every step-2 statistic is per variant given step 1, so hard calls get the
values :func:`~mixmogam.twostep.hratt` gives the same variants, whatever
the blocks (up to the summation order of one product, ~1e-16 relative,
when the storage differs). Dosages are standardized and tested as values,
in float64; integer dosages give the hard-call statistics up to float32
rounding of the stored calls (~1e-7 relative).
"""

from __future__ import annotations

from contextlib import ExitStack, contextmanager
from dataclasses import fields, replace
import json
import os
import warnings
from os import PathLike
from pathlib import Path
from tempfile import mkstemp
from types import SimpleNamespace
from typing import Optional

import numpy as np

from mixmogam._loco import _chrom_key, _projected_norms
from mixmogam.genotypes import Dosages, Genotypes
from mixmogam.results import GwasResult

__all__ = ["HrattStep1", "hratt_step1", "hratt_step2"]

FORMAT = "mixmogam-hratt-step1"
FORMAT_VERSION = 1
# denominator="marker" has its own number. Version 1 readers would test it
# against the pooled variance.
FORMAT_MARKER = 2
# Bytes of genotype storage (dosages: float64 values) per step-2 block.
CHUNK_BYTES = 256 * 1024**2
# Validate source metadata before scoring, independently of the genotype budget.
_CHROM_CHECK_VARIANTS = 8192


@contextmanager
def _atomic_output(path):
    """Keep the original file until the writer has closed its last block."""
    dest = Path(os.fsdecode(path))
    # write_csv infers both delimiter and compression from the filename.
    suffix = "".join(dest.suffixes[-2:]) if dest.suffix.lower() == ".gz" else dest.suffix
    fd, tmp = mkstemp(dir=dest.parent, prefix=".mixmogam-", suffix=suffix)
    os.close(fd)
    try:
        yield tmp
        os.replace(tmp, dest)
    finally:
        Path(tmp).unlink(missing_ok=True)


class HrattStep1:
    """A fitted HRATT step 1: what step 2 tests variants against.

    Made by :func:`hratt_step1`; :meth:`save` and :meth:`load` keep it in a
    file. ``sample_ids`` are the analysed samples in model order,
    ``loco_groups`` the chromosome groups (step 2 tests a variant against
    its chromosome's group), ``extra`` the step-1 records that results carry
    (h2, alpha, structure, lambda, relatedness, ...).

    In the process that fitted it, it also keeps the step-1 panel's prepared
    genotypes, so step 2 on that panel (the same ``Genotypes`` object, its
    calls, chromosome assignments and sample IDs unchanged) skips a pass.
    A loaded fit recomputes the moments. ``del`` it to
    release them. ``sample_ids`` is a read-only view of the fit's own copy:
    later changes to the caller's arrays do not relabel the fit.
    """

    def __init__(self, state: dict, setup, panel: dict, cache: Optional[dict] = None):
        ids = np.array(panel["sample_ids"], dtype=str, copy=True)
        if len(set(ids.tolist())) != ids.size:
            raise ValueError("step-1 sample IDs must be unique as strings")
        ids.flags.writeable = False
        self._state, self._setup, self._cache = state, setup, cache
        self._panel = {**panel, "sample_ids": ids}

    @property
    def sample_ids(self) -> np.ndarray:
        """Read-only sample identifiers in fit order."""
        return self._panel["sample_ids"].view()

    @property
    def loco_groups(self) -> list:
        """Chromosome labels for the fitted LOCO groups."""
        return list(self._panel["labels"])

    @property
    def trait(self) -> str:
        """Trait type used to fit the predictor."""
        return self._state["trait"]

    @property
    def extra(self) -> dict:
        """Step 1 diagnostics with private copies of the group corrections."""
        from mixmogam.twostep import _hratt_extra
        return _hratt_extra(self._state)

    @property
    def n(self) -> int:
        """Number of samples in the fit."""
        return int(self._panel["sample_ids"].size)

    def __repr__(self):
        return (f"HrattStep1(trait={self.trait!r}, n={self.n}, "
                f"groups={len(self._panel['labels'])})")

    def save(self, path) -> None:
        """Write step 1 to ``path`` (NumPy ``.npz``; arrays and a JSON
        record, no pickles), to be read by :meth:`load`."""
        from mixmogam import __version__

        arrays: dict = {}
        setup = {f.name: getattr(self._setup, f.name) for f in fields(self._setup)
                 if f.name != "lg"}
        if not self._state["binary"] and not self._state["weighted"] and self._state["rel"] is None:
            # Step 2 uses the stored LOCO residuals and the panel's Q.
            for name in ("y", "y_p", "X", "y_raw", "X_raw", "Q_raw"):
                setup[name] = None
        version = FORMAT_MARKER if self._state["correction"] == "marker" else FORMAT_VERSION
        record = {"format": FORMAT, "format_version": version, "mixmogam": __version__,
                  "state": _encode(self._state, arrays, "state"),
                  "setup": _encode(setup, arrays, "setup"),
                  "panel": _encode(self._panel, arrays, "panel")}
        arrays["__record__"] = np.frombuffer(json.dumps(record).encode(), dtype=np.uint8)
        with _atomic_output(path) as tmp, open(tmp, "wb") as fh:
            np.savez(fh, **arrays)

    @classmethod
    def load(cls, path) -> "HrattStep1":
        """Read a step 1 written by :meth:`save`."""
        from mixmogam.twostep import _Setup

        with np.load(path, allow_pickle=False) as data:
            arrays = {key: data[key] for key in data.files}
        record = json.loads(arrays.pop("__record__").tobytes().decode())
        if record.get("format") != FORMAT or record.get("format_version") not in (FORMAT_VERSION, FORMAT_MARKER):
            raise ValueError(f"{path} is not a mixmogam HRATT step-1 file "
                             f"(format {FORMAT!r} version {FORMAT_VERSION} or {FORMAT_MARKER})")
        state = _decode(record["state"], arrays)
        setup_fields = _decode(record["setup"], arrays)
        setup_fields.pop("n_struct", None)  # retired within format 1
        setup = _Setup(lg=None, **setup_fields)
        panel = _decode(record["panel"], arrays)
        return cls(state, setup, panel)


def hratt_step1(y, gt, X=None, *, transform: Optional[str] = None, **options) -> HrattStep1:
    """Fit HRATT's step 1 (:func:`mixmogam.twostep.hratt`, same arguments)
    and return it for :func:`hratt_step2`.

    The structure test, relatedness, variance components, prior selection,
    LOCO scores and their calibration (lambda, kappa_g) are those of
    :func:`~mixmogam.twostep.hratt` on ``gt``. ``model_snps`` works as there:
    step 1 then fits on the subset of ``gt``. ``denominator="spectral"`` has
    per-variant factors only for step-1 variants and is not available.
    ``relatedness_correction="gls"`` with ``relatedness_options["denominator"]
    = "gamma"`` fixes gamma here, on ``gt``'s variants. ``transform`` is that
    of :func:`mixmogam.gwas`.
    """
    from mixmogam import twostep
    from mixmogam.phenotypes import _transformed, _warn_extreme_value

    if options.get("denominator", "constant") == "spectral":
        raise ValueError("denominator='spectral' has per-variant factors only for the step-1 "
                         "panel; use mixmogam.twostep.hratt for it")
    if transform is not None:
        y = _transformed(y, X, transform, options)
    state, cache = twostep._hratt_stage1(y, gt, X, **options)
    st = cache["st_test"]
    if transform is not None:
        state["extra"]["transform"] = transform
    elif not state["binary"] and not state["weighted"]:
        _warn_extreme_value(st.y_raw, X)
    test_cache: dict = {}
    if state["correction"] == "gls" and state["rel_opt"]["denominator"] == "gamma":
        from mixmogam._relatedness import gls_gamma, gls_prepare

        rel, opt = state["rel"], state["rel_opt"]
        Wp = st.lg.project(state["resid"])
        Q = st.lg.Q if st.lg.Q.shape[1] else np.ones((st.lg.n, 1)) / np.sqrt(st.lg.n)
        vinv, b = gls_prepare(Q, Wp, rel, state["extra"]["relatedness"]["s_f"],
                              state["extra"]["relatedness"]["s_e"], opt["max_cluster"])
        seed = 0 if state["random_state"] is None else state["random_state"]
        state["gls_gamma"] = gls_gamma(st.lg, vinv, opt["n_gamma"],
                                       np.random.default_rng([seed, 0x7663]))
        # Gamma is fixed: step 2 needs only P w, so the fit keeps no inverses.
        test_cache.update({"Wp": Wp, "gls": (None, b)})
    extra = state["extra"]
    if any(extra.get(key) is False for key in ("cv_converged", "loco_converged")):
        warnings.warn("variational fit did not converge; inspect cv_converged/loco_converged "
                      "before using results", RuntimeWarning, stacklevel=2)
    panel = {"sample_ids": np.asarray(gt.sample_ids), "labels": list(st.labels),
             "Q": st.lg.Q, "n_groups": int(st.lg.n_groups), "block": int(st.lg.block),
             "dtype": st.lg.dtype.name}
    return HrattStep1(state, replace(st, lg=None), panel,
                      cache={"gt": gt, "test": test_cache, **cache})


def _check_destinations(paths, *, inputs=(), mapped=()):
    """Catch hard links and filesystem aliases before truncating any output."""
    seen = {(s.st_dev, s.st_ino) for s in map(os.stat, inputs)}
    seen.update(mapped)
    with ExitStack() as cleanup:
        for path in paths:
            path = os.path.realpath(os.fsdecode(path))
            try:
                info = os.stat(path)
            except FileNotFoundError:
                # The writer checks for collisions among new outputs.
                if inputs or mapped:
                    continue
                # Only the filesystem knows whether two new names coincide.
                with open(path, "xb") as fh:
                    cleanup.callback(os.unlink, path)
                    info = os.fstat(fh.fileno())
            key = info.st_dev, info.st_ino
            if key in seen:
                raise ValueError("out paths must be distinct from each other and input files")
            seen.add(key)


def _check_sources(paths, sources):
    """Protect known files before the first block, even for later chromosomes."""
    from mixmogam.io import _genotype_files
    inputs, mapped = [], set()
    for source in sources:
        if isinstance(source, (str, PathLike)):
            inputs.extend(_genotype_files(str(source), "pgen"))
        elif isinstance(source, Genotypes):
            stamp = getattr(getattr(source.G, "data", None), "_mixmogam_file_stamp", None)
            if stamp is not None:
                mapped.add(stamp[:2])
    if inputs or mapped:
        _check_destinations(paths, inputs=inputs, mapped=mapped)


def hratt_step2(step1, genotypes, *, n_threads: int = 1, chunk_bytes: float = CHUNK_BYTES,
                out=None, genome_build: Optional[str] = None, packed: bool = True):
    """Test variants against a fitted step 1 (HRATT's step 2).

    ``step1``: a :class:`HrattStep1` (or a list of them: several traits,
    whose blocks are read once). ``genotypes``: a
    :class:`~mixmogam.genotypes.Genotypes`, a
    :class:`~mixmogam.genotypes.Dosages`, or an iterable of them (files per
    chromosome; :func:`mixmogam.io.bgen.iter_bgen_dosages`). Each must hold
    every step-1 sample (others are ignored; any order) and only variants on
    chromosomes of step 1's LOCO groups. Variants are read in blocks of about
    ``chunk_bytes`` of storage (a memory-mapped bed file is read once, with
    drop-behind), so memory is bounded by one block and the per-sample
    arrays, whatever the number of variants.

    When testing the fitting panel again, pass the in-memory fit and the
    original ``Genotypes`` object to reuse the prepared genotype moments.
    A fit loaded from disk recomputes them in one extra pass over the panel.

    A PGEN path or prefix (also within an iterable) reads compressed rare
    hard calls directly for compatible quantitative fits. Other records
    use the ordinary hard-call scan. The ``packed`` option selects their storage.

    Hard calls get the statistics of :func:`~mixmogam.twostep.hratt`.
    Dosages are tested for unweighted quantitative traits with the lambda,
    kappa_g or marker variance (binary, weighted and GLS tests need hard calls); the
    carrier-family columns of relatedness runs are NaN for them.

    Returns a :class:`~mixmogam.results.GwasResult` (a list, for a list of
    step 1s). With ``out`` (a path, or one per step 1) the blocks are
    streamed to temporary files. After all tests succeed each destination
    is replaced atomically and a summary ``{"variants": count, "out":
    paths}`` is returned instead. ``genome_build`` declares the results'
    coordinate assembly (no liftover). Keep outputs separate from inputs.
    PGEN paths and mapped BED sources in lists and tuples are checked up
    front. A one-pass iterator cannot expose its future inputs in advance.
    """
    single = isinstance(step1, HrattStep1)
    fits = [step1] if single else list(step1)
    if not fits or not all(isinstance(f, HrattStep1) for f in fits):
        raise TypeError("step1 must be a HrattStep1 or a list of them")
    from mixmogam._vb import _validate_n_threads

    n_threads = _validate_n_threads(n_threads)
    if (isinstance(chunk_bytes, (bool, np.bool_))
            or not isinstance(chunk_bytes, (int, float, np.integer, np.floating))
            or not np.isfinite(chunk_bytes) or chunk_bytes <= 0):
        raise ValueError("chunk_bytes must be finite and positive")

    def finish(res):
        res.genome_build = genome_build
        return res

    paths = None
    if out is not None:
        paths = [out] if isinstance(out, (str, bytes)) or hasattr(out, "__fspath__") else list(out)
        if len(paths) != len(fits):
            raise ValueError("out needs one path per step 1")
        resolved = [os.path.realpath(os.fsdecode(p)) for p in paths]
        if len(set(resolved)) != len(resolved):
            raise ValueError("out paths must be distinct")
    # The step-1 panel itself, in the fitting process: hratt()'s exact pass.
    if (paths is None and isinstance(genotypes, Genotypes)
            and all(f._cache is not None and f._cache["gt"] is genotypes
                    and np.array_equal(np.asarray(genotypes.sample_ids, dtype=str),
                                       f._panel["sample_ids"]) for f in fits)):
        from mixmogam.twostep import _hratt_test

        results = [finish(_hratt_test(f._state, f._cache["st_test"], genotypes, n_threads,
                                      rsU=f._cache["rsU"],
                                      cache=dict(f._cache["test"]))) for f in fits]
        return results[0] if single else results
    sources = [genotypes] if isinstance(genotypes, (Genotypes, Dosages, str, PathLike)) else genotypes
    if paths is not None and isinstance(sources, (list, tuple)):
        _check_sources(paths, sources)
    runner = _Runner(fits, n_threads, float(chunk_bytes))
    written = 0
    parts = [[] for _ in fits]
    schemas = [None] * len(fits)
    unavailable = [{} for _ in fits]  # saddlepoint tails without a p-value, summed over blocks
    from mixmogam._spa import _UNAVAILABLE_WARNING, _warn_unavailable

    with ExitStack() as pending:
        if paths is not None:
            if len(paths) > 1:
                _check_destinations(resolved)
            staged = [pending.enter_context(_atomic_output(path)) for path in paths]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("once")
            for source in sources:
                for block in runner.blocks(source, packed=packed):
                    if paths is None:
                        # Iterators may refill their arrays at the next yield.
                        # Every trait saw the same variants, so one copy suffices.
                        for field in ("chromosome", "position", "variant_ids", "effect_allele", "other_allele"):
                            values = getattr(block[0], field)
                            if values is not None:
                                snapshot = values.copy()
                                for res in block:
                                    setattr(res, field, snapshot)
                    for k, res in enumerate(block):
                        finish(res)
                        for reason, count in res.extra.get("spa_unavailable", {}).items():
                            unavailable[k][reason] = unavailable[k].get(reason, 0) + count
                        if paths is None:
                            parts[k].append(res)
                        else:
                            cols = tuple(res._csv_columns())
                            if schemas[k] is None:
                                schemas[k] = cols
                            elif cols != schemas[k]:
                                raise ValueError(
                                    f"streamed result block columns {cols} do not match "
                                    f"the header {schemas[k]}")
                            res.write_csv(staged[k], append=written > 0)
                    written += len(block[0])
            if written == 0:
                raise ValueError("no variants to test")
        seen = set()
        for w in caught:
            key = (w.category, str(w.message))
            # A block's count of unavailable tails is replaced by the total below.
            if key not in seen and not key[1].startswith(_UNAVAILABLE_WARNING):
                seen.add(key)
                warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
        for counts in unavailable:
            _warn_unavailable(counts)
    if paths is not None:
        return {"variants": written, "out": paths}
    results = [GwasResult.concat(p) for p in parts]
    return results[0] if single else results


class _Runner:
    """Step 2's block loop. Each block of a source is read once; step 1s
    fitted on the same samples, covariates, row scale and LOCO groups share
    its sample selection and prepared genotypes (the moments are the costly
    pass), others get their own."""

    def __init__(self, fits, n_threads: int, chunk_bytes: float):
        self.fits = fits
        self.n_threads = n_threads
        self.chunk_bytes = chunk_bytes
        self.caches = [{} for _ in fits]
        self.pgen_scores = None
        self.shared = []  # lists of fit indices
        for k, f in enumerate(fits):
            for members in self.shared:
                g = fits[members[0]]
                if (np.array_equal(f._panel["sample_ids"], g._panel["sample_ids"])
                        and _labels(f) == _labels(g)
                        and f._panel["dtype"] == g._panel["dtype"]
                        and f._panel["block"] == g._panel["block"]
                        and np.array_equal(f._panel["Q"], g._panel["Q"])
                        and _same(f._setup.s, g._setup.s)):
                    members.append(k)
                    break
            else:
                self.shared.append([k])
        self.ids = [fits[m[0]]._panel["sample_ids"] for m in self.shared]
        self.group_of = []
        for m in self.shared:
            mapping = {}
            for g, label in enumerate(fits[m[0]]._panel["labels"]):
                for c in label:
                    key = _chrom_key(c)
                    if key in mapping and mapping[key] != g:
                        raise ValueError(
                            f"step-1 LOCO groups {mapping[key]} and {g} collide on normalized "
                            f"chromosome key {key!r}; harmonize chromosome labels before step 1")
                    mapping[key] = g
            self.group_of.append(mapping)
        self._ids_ref, self._index = None, None

    def _sample_index(self, ids) -> list:
        """Per sharing group, the rows of its samples in ``ids`` (None: the
        same samples in the same order). Kept while ``ids`` holds the values
        it was built from: callers may refill one buffer between sources."""
        ids_s = np.asarray(ids, dtype=str)
        if self._ids_ref is not None and np.array_equal(ids_s, self._ids_ref):
            return self._index
        where = None
        index = []
        for want in self.ids:
            if want.size == ids_s.size and np.array_equal(want, ids_s):
                index.append(None)
                continue
            if where is None:
                where = {s: i for i, s in enumerate(ids_s)}
                if len(where) != ids_s.size:
                    raise ValueError("genotype sample IDs must be unique as strings")
            missing = [s for s in want if s not in where]
            if missing:
                raise KeyError(f"{len(missing)} step-1 samples are absent from the genotypes "
                               f"(e.g. {missing[:3]})")
            index.append(np.fromiter((where[s] for s in want), dtype=np.int64, count=want.size))
        self._ids_ref, self._index = ids_s.copy(), index
        return index

    def _group_keys(self, h, chroms):
        keys = [_chrom_key(c) for c in chroms]
        unknown = [str(c) for c, k in zip(chroms, keys) if k not in self.group_of[h]]
        if unknown:
            raise ValueError(f"variants on chromosomes {unknown} have no LOCO group in step 1; "
                             "test only the chromosomes step 1 was fitted on")
        return keys

    def _groups(self, h: int, chromosome) -> np.ndarray:
        chromosome = np.asarray(chromosome)
        if chromosome.size and (chromosome == chromosome[0]).all():
            key, = self._group_keys(h, chromosome[:1])
            return np.full(chromosome.size, self.group_of[h][key], dtype=np.int64)
        chroms, inverse = np.unique(chromosome, return_inverse=True)
        keys = self._group_keys(h, chroms)
        return np.array([self.group_of[h][k] for k in keys], dtype=np.int64)[inverse.ravel()]

    def _group_blocks(self, chromosome, step):
        layouts = range(len(self.shared))
        if chromosome.size > step:
            # A bad label anywhere in this source must fail before its first
            # output. Preflight needs only the distinct labels, no inverse.
            for a in range(0, chromosome.size, _CHROM_CHECK_VARIANTS):
                chroms = np.unique(chromosome[a:a + _CHROM_CHECK_VARIANTS])
                for h in layouts:
                    self._group_keys(h, chroms)
        for a in range(0, chromosome.size, step):
            b = min(a + step, chromosome.size)
            yield a, b, [self._groups(h, chromosome[a:b]) for h in layouts]

    def blocks(self, source, *, packed=True):
        if isinstance(source, (str, PathLike)):
            from mixmogam._pgen_score import pgen_blocks
            yield from pgen_blocks(self, source, packed)
        elif isinstance(source, Dosages):
            yield from self._dosage_blocks(source)
        elif isinstance(source, Genotypes):
            yield from self._call_blocks(source)
        else:
            raise TypeError("genotypes must be Genotypes, Dosages, a PGEN path or an iterable of these")

    def _call_blocks(self, gt):
        from mixmogam._loco import LocoGenotypes
        from mixmogam._packed import PackedCalls
        from mixmogam._stream import Readahead
        from mixmogam.genotypes import _copy_samples, _variant_major
        from mixmogam.twostep import _hratt_test

        index = self._sample_index(gt.sample_ids)
        packed = gt.packed
        row_bytes = (gt.n_samples + 3) // 4 if packed else gt.n_samples
        step = max(1, int(self.chunk_bytes // max(row_bytes, 1)))
        advise = Readahead.for_array(gt.G.data, step * row_bytes) if packed else None
        if advise is not None:
            advise.begin()
        for a, b, groups in self._group_blocks(gt.chromosome, step):
            if advise is not None:
                advise.at(np.arange(a, b))
            block = gt.G.take_variants(slice(a, b)) if packed else gt.G[:, a:b]
            out = [None] * len(self.fits)
            for h, members in enumerate(self.shared):
                calls, rows = block, index[h]
                if rows is not None:
                    if isinstance(calls, PackedCalls):
                        calls = calls.take_samples(rows, n_threads=self.n_threads, in_memory=True)
                    else:
                        order = "F" if _variant_major(calls) else "C"
                        calls = _copy_samples(calls, rows, np.empty((rows.size, b - a),
                                                                    dtype=np.int8, order=order))
                head = self.fits[members[0]]
                sub = Genotypes._from_validated(
                    calls, sample_ids=head._panel["sample_ids"],
                    chromosome=gt.chromosome[a:b], position=gt.position[a:b],
                    variant_ids=gt.variant_ids[a:b],
                    allele1=None if gt.allele1 is None else gt.allele1[a:b],
                    allele2=None if gt.allele2 is None else gt.allele2[a:b])
                moments = None
                if rows is None and head._cache is not None and head._cache["gt"] is gt:
                    trained = head._cache["st_test"].lg
                    trained._check_source()
                    moments = (trained.mean[a:b], trained.sd[a:b],
                               trained._projection[a:b], trained.zz[a:b])
                lg = LocoGenotypes(sub, groups[h], head._panel["Q"],
                                   block=head._panel["block"], dtype=head._panel["dtype"],
                                   n_threads=self.n_threads, row_scale=head._setup.s,
                                   n_groups=head._panel["n_groups"], moments=moments)
                for k in members:
                    f = self.fits[k]
                    out[k] = _hratt_test(f._state, replace(f._setup, lg=lg), sub, self.n_threads,
                                         cache=self.caches[k])
                del lg, sub, calls
            yield out

    def _dosage_blocks(self, dos):
        for f in self.fits:
            st = f._state
            if st["binary"] or st["weighted"] or st["correction"] == "gls":
                raise ValueError("dosages are tested for unweighted quantitative traits with the "
                                 "lambda, kappa_g or marker variance; use hard calls for binary, "
                                 "weighted or GLS tests")
        index = self._sample_index(dos.sample_ids)
        n = max(ids.size for ids in self.ids)
        step = max(1, int(self.chunk_bytes // max(8 * n, 1)))
        for a, b, block_groups in self._group_blocks(dos.chromosome, step):
            meta = SimpleNamespace(chromosome=dos.chromosome[a:b], position=dos.position[a:b],
                                   variant_ids=dos.variant_ids[a:b],
                                   allele1=None if dos.allele1 is None else dos.allele1[a:b],
                                   allele2=None if dos.allele2 is None else dos.allele2[a:b])
            out = [None] * len(self.fits)
            for h, members in enumerate(self.shared):
                rows = index[h]
                if rows is None:
                    D = np.array(dos.values[:, a:b], dtype=np.float64)
                else:
                    # Row selection already owns its buffer.
                    D = dos.values[rows, a:b].astype(np.float64, copy=False)
                mean, sd = _standardize_dosages(D)
                groups = block_groups[h]
                zz = _dosage_norms(D, self.fits[members[0]]._panel["Q"])
                bounds = np.r_[0, np.flatnonzero(groups[1:] != groups[:-1]) + 1, groups.size]
                for k in members:
                    out[k] = _dosage_test(self.fits[k], D, mean, sd, zz, groups, bounds, meta,
                                          self.caches[k])
                del D
            yield out


def _standardize_dosages(D: np.ndarray):
    """Standardize the (n, k) block in place as calls are: mean and SD over
    the observed values (population SD), missing values at the mean (0)."""
    missing = np.isnan(D)
    obs = ~missing
    n_obs = obs.sum(axis=0)
    obs_min = np.min(D, axis=0, where=obs, initial=np.inf)
    obs_max = np.max(D, axis=0, where=obs, initial=-np.inf)
    # Detect empty, single-call and constant-observed columns before subtracting
    # the mean so rounding residuals on constant dosages cannot test missingness.
    flat = (n_obs < 2) | (obs_min >= obs_max)
    count = np.maximum(n_obs, 1)
    D[missing] = 0.0
    mean = D.sum(axis=0) / count
    mean[n_obs == 0] = np.nan
    D -= mean
    D[missing] = 0.0
    sd = np.sqrt(np.einsum("ij,ij->j", D, D) / count)
    flat |= ~(sd > 0.0)
    if flat.any():
        D[:, flat] = 0.0
        sd[flat] = 0.0
    D /= np.where(sd > 0, sd, 1.0)
    return mean, sd


def _dosage_norms(Z: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """For nearly explained dosages, keep the residual in the scoring buffer."""
    norm0 = np.einsum("ij,ij->j", Z, Z)
    C = Z.T @ Q
    zz = norm0 - np.einsum("ij,ij->i", C, C)
    # Subtracting squared norms loses precision near the covariate span.
    # A single column of scratch suffices even for a whole block of aliases.
    for j in np.flatnonzero((norm0 > 0) & (zz <= np.sqrt(np.finfo(float).eps) * norm0)):
        zz[j] = _projected_norms(Z[:, j:j+1].T, Q, C[j:j+1])[0]
    return zz


def _dosage_scores(Z: np.ndarray, Wp: np.ndarray, groups, bounds) -> np.ndarray:
    """Dot each dosage column with its LOCO residual."""
    num = np.empty(groups.size)
    if bounds.size - 1 <= 2 * Wp.shape[1]:
        for lo, hi in zip(bounds[:-1], bounds[1:]):
            w = np.ascontiguousarray(Wp[:, groups[lo]])
            np.einsum("ij,i->j", Z[:, lo:hi], w, out=num[lo:hi])
    else:
        # Interleaved chromosomes can leave hundreds of tiny runs. Gather
        # their residuals in tiles of at most 8 MiB, or one column.
        width = max(1, (8 * 1024**2) // Wp[:, 0].nbytes)
        for lo in range(0, groups.size, width):
            hi = min(lo + width, groups.size)
            np.einsum("ij,ij->j", Z[:, lo:hi], Wp[:, groups[lo:hi]], out=num[lo:hi])
    return num


def _dosage_test(fit: HrattStep1, Z: np.ndarray, mean, sd, zz, groups, bounds, meta, cache) -> GwasResult:
    """Step 2 of an unweighted quantitative trait for standardized dosage
    rows ``Z`` (n, k): the statistics of :func:`mixmogam.twostep._hratt_test`
    with the values in place of decoded calls."""
    from mixmogam.twostep import _result

    state, setup = fit._state, fit._setup
    Q = fit._panel["Q"]
    if "Wp" not in cache:
        W = state["resid"]
        cache["Wp"] = W - Q @ (Q.T @ W) if Q.shape[1] else W - W.mean(axis=0)
    if "wn" not in cache:
        cache["wn"] = np.einsum("ij,ij->j", state["resid"], state["resid"])
    Wp, wn = cache["Wp"], cache["wn"]
    num = _dosage_scores(Z, Wp, groups, bounds)
    with np.errstate(divide="ignore", invalid="ignore"):
        U = setup.n_eff * num * num / (zz * wn[groups])
    U[~(zz > 0)] = np.nan
    lam, sy, kap = state["lam"], state["sy"], state["kap_g"]
    ok = zz > 0
    extra = fit.extra
    correction = None if kap is None else kap[groups] * state["c_X"]
    if state["correction"] == "marker":
        from mixmogam._marker import _dosage_sd, variance_ratio

        v = state["variance"]
        correction = variance_ratio(_dosage_sd(Z, v["codes"], v["size"], v["df"]), v["energy"], groups,
                                    np.where(ok, zz * wn[groups] / setup.n_eff, 0.0))
        extra["calibration_by_variant"] = correction
    with np.errstate(divide="ignore", invalid="ignore"):
        if correction is not None:
            chi2 = U / correction
            beta_z = np.where(ok, num / zz * sy, np.nan)
            se_z = np.where(ok, sy * np.sqrt(wn[groups] * correction / (setup.n_eff * zz)), np.nan)
        else:
            chi2 = lam * U
            beta_z = np.where(ok, lam * num / zz * sy, np.nan)
            se_z = np.where(ok, sy * np.sqrt(lam * wn[groups] / (setup.n_eff * zz)), np.nan)
    extra["dosage"] = True
    if state["rel"] is not None:  # carriers are not defined for dosages: the columns stay
        k = Z.shape[1]
        extra.update({"carrier_families": np.full(k, np.nan),
                      "few_carrier_families": np.zeros(k, dtype=bool),
                      "carrier_families_p": float(state["rel_opt"]["carrier_families_p"]),
                      "n_few_carrier_families": 0})
    lg = SimpleNamespace(sd=sd, mean=mean, n=Z.shape[0], n_groups=fit._panel["n_groups"])
    return _result(SimpleNamespace(lg=lg, labels=fit._panel["labels"]), meta, chi2, beta_z,
                   se_z, extra)


def _labels(fit) -> list:
    return [tuple(_chrom_key(c) for c in label) for label in fit._panel["labels"]]


def _same(a, b) -> bool:
    if a is None or b is None:
        return a is None and b is None
    return np.array_equal(a, b)


# Step-1 files: arrays in the npz, everything else as JSON.
def _encode(obj, arrays: dict, path: str):
    from mixmogam._relatedness import Relatedness

    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, (int, float)):
        return obj
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, np.ndarray):
        key = f"a{len(arrays)}"
        if obj.dtype == object:
            if not all(isinstance(v, str) for v in obj.ravel()):
                raise TypeError(f"{path}: object arrays must hold strings")
            arrays[key] = obj.astype(str)
            return {"__array__": key, "object": True}
        arrays[key] = obj
        return {"__array__": key}
    if isinstance(obj, Relatedness):
        u = obj.upper.tocoo()
        return {"__relatedness__": {"n": obj.n, "source": obj.source,
                                    "i": _encode(u.row, arrays, path),
                                    "j": _encode(u.col, arrays, path),
                                    "r": _encode(u.data, arrays, path)}}
    if isinstance(obj, tuple):
        return {"__tuple__": [_encode(v, arrays, f"{path}[{i}]") for i, v in enumerate(obj)]}
    if isinstance(obj, list):
        return [_encode(v, arrays, f"{path}[{i}]") for i, v in enumerate(obj)]
    if isinstance(obj, dict):
        if all(isinstance(k, str) and not k.startswith("__") for k in obj):
            return {k: _encode(v, arrays, f"{path}.{k}") for k, v in obj.items()}
        return {"__items__": [[_encode(k, arrays, path), _encode(v, arrays, f"{path}[{k!r}]")]
                              for k, v in obj.items()]}
    raise TypeError(f"{path}: cannot store a {type(obj).__name__} in a step-1 file")


def _decode(obj, arrays: dict):
    from mixmogam._relatedness import Relatedness

    if isinstance(obj, list):
        return [_decode(v, arrays) for v in obj]
    if not isinstance(obj, dict):
        return obj
    if "__array__" in obj:
        a = arrays[obj["__array__"]]
        return a.astype(object) if obj.get("object") else a
    if "__tuple__" in obj:
        return tuple(_decode(v, arrays) for v in obj["__tuple__"])
    if "__items__" in obj:
        return {_hashable(_decode(k, arrays)): _decode(v, arrays) for k, v in obj["__items__"]}
    if "__relatedness__" in obj:
        r = obj["__relatedness__"]
        return Relatedness(r["n"], _decode(r["i"], arrays), _decode(r["j"], arrays),
                           _decode(r["r"], arrays), source=r["source"])
    return {k: _decode(v, arrays) for k, v in obj.items()}


def _hashable(key):
    return tuple(key) if isinstance(key, list) else key
