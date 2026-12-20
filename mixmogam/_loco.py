"""Leave-one-chromosome-out (LOCO) infrastructure for the two-step engines.

:class:`LocoGenotypes` presents the genotypes as standardized,
covariate-projected SNP blocks that never straddle a LOCO group. One pass
over the blocks applies every LOCO kinship at once: with per-group
products ``S_g = Z_g' (Z_g P)``, the LOCO product for group ``g`` is
``(sum_h S_h - S_g) / (M - M_g)``. That is how BOLT-LMM batches its 22
leave-one-chromosome-out solves into GEMMs, and it is the only way the
kinship enters (no n x n matrix is formed).
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from mixmogam._fast import HAS_NUMBA
from mixmogam._packed import PackedCalls
from mixmogam.genotypes import MISSING

__all__ = ["loco_groups", "LocoGenotypes"]


def _residual_cutoff(n, dtype):
    """Squared projected norm below which storage rounding can dominate."""
    return n * np.sqrt(np.finfo(dtype).eps)



# Unprojected rows decoded per slice by one-pass consumers (products,
# predictions, statistics), whatever the parent block size. A 16 MiB slice
# stays in cache between decoding and its two
# products (fastest at n = 10,000), but large samples need enough rows to
# amortize the n x columns accumulation per slice (256 rows were fastest at
# n = 50,000), up to a 512 MiB slice.
_SLICE_BYTES = 16 * 1024**2
_MIN_SLICE_ROWS = 256
# The 256-row floor keeps BLAS products efficient, but at biobank sample
# sizes it would cost 256 x n x 4 bytes (410 MB at n = 400k); it yields to
# this byte cap (binding only above n = 65,536 float32 samples).
_MIN_SLICE_BYTES_CAP = 64 * 1024**2
_MAX_SLICE_BYTES = 512 * 1024**2
# float64 projection scratch when projected rows are materialized.
_PROJECT_WORK_BYTES = 32 * 1024**2

# Explicit preparation scratch (float64 tile, mask and temporaries). Native
# BLAS workspace is outside this budget; at least one variant is prepared.
_STANDARDIZE_WORK_BYTES = 64 * 1024**2


def _chrom_key(c) -> str:
    return str(c).removeprefix("chr").removeprefix("CHR")


def _projected_norms(Z, Q, coefficients):
    """Project standardized rows in place and measure their residuals directly."""
    norm0 = np.einsum("ij,ij->i", Z, Z)
    if not Q.shape[1]:
        return norm0
    Z -= coefficients @ Q.T
    zz = np.einsum("ij,ij->i", Z, Z)
    # As in a matrix rank test, allow for the length of the reductions.
    rtol = max(32, Q.shape[0]) * np.finfo(float).eps
    return np.where(zz > rtol**2 * norm0, zz, 0.0)


def loco_groups(chromosome, max_groups: int = 25) -> tuple[np.ndarray, list]:
    """Group variants for LOCO; returns (group index per variant, labels).

    One group per chromosome. With more than ``max_groups`` chromosomes
    (e.g. simulated data where every LD block is a "chromosome"),
    consecutive chromosomes are merged into ``max_groups`` groups of
    balanced variant counts -- BOLT-LMM's option of partitioning the genome
    into segments. Each label is the tuple of chromosomes in the group.
    """
    chromosome = np.asarray(chromosome)
    if (not isinstance(max_groups, (int, np.integer)) or max_groups < 2
            or chromosome.ndim != 1 or chromosome.size == 0):
        raise ValueError("LOCO needs a non-empty chromosome vector and at least two allowed groups")
    chroms, inverse, counts = np.unique(chromosome, return_inverse=True,
                                        return_counts=True)
    seen: dict[str, object] = {}
    for c in chroms:
        key = _chrom_key(c)
        if key in seen:
            raise ValueError(
                f"ambiguous chromosome labels {seen[key]!r} and {c!r} normalize to "
                f"{key!r}; harmonize chromosome names before LOCO grouping")
        seen[key] = c
    if chroms.size <= max_groups:
        return inverse.astype(np.int64), [(c,) for c in chroms]
    target = np.cumsum(counts) / counts.sum() * max_groups
    chrom_group = np.minimum(np.floor(target - 1e-9).astype(np.int64), max_groups - 1)
    # make labels contiguous 0..G-1 (empty groups are possible for skewed counts)
    _, chrom_group = np.unique(chrom_group, return_inverse=True)
    labels = [tuple(chroms[chrom_group == g]) for g in range(chrom_group.max() + 1)]
    return chrom_group[inverse].astype(np.int64), labels


class LocoGenotypes:
    """Standardized, covariate-projected genotypes grouped for LOCO.

    Per variant: mean and standard deviation over called genotypes, no-calls
    set to the mean (0 after centering), and the covariate space projected
    out: Z = z (I - QQ') with Q an orthonormal basis of the covariates
    (BOLT-LMM's treatment of covariates).

    Z itself is never stored. A hard call takes three values, so preparation
    keeps each variant's standardized call values (decoded by table lookup),
    its covariate coefficients c = z Q (``_projection``) and the squared norm
    of its projected values (``zz``). Consumers remove covariates on the
    sample side, Z P = z (I - QQ') P and Z' T = (I - QQ') z' T, or add
    rank-q corrections from the coefficients to products of unprojected rows
    (Gram matrices, LD scores). Every pass decodes its slices of
    unprojected values from the stored calls, int8 or two-bit
    (:class:`~mixmogam._packed.PackedCalls`, which reads a quarter of the
    bytes); no float copy of the genotypes is retained.

    This is a prepared view of a fixed genotype dataset: the genotype
    storage must remain unchanged throughout its lifetime. Replacement or
    reshaping is rejected; in-place edits cannot be detected without an
    additional full data pass and are unsupported. Construct a new object
    after changing genotypes. Covariates and group assignments are copied
    during preparation, so changes to the caller's arrays do not alter it.

    Parameters
    ----------
    gt : Genotypes
    groups : (m,) LOCO group index per variant (see :func:`loco_groups`)
    Q : (n, q) orthonormal covariate basis (None: centering only)
    block : SNPs per group-pure block
    dtype : precision of decoded rows, of the products computed from them
        and of stored Gram matrices (default float32); moments, covariate
        coefficients and norms stay float64
    row_scale : (n,) positive sample scale s, or None
        Present the genotypes of a row-scaled (weighted) model: decoded rows
        are s * z, and ``Q`` must then be an orthonormal basis of the scaled
        covariates diag(s) X, so the coefficients c = Q'(s z) and the norms
        ``zz`` = sum_i s_i^2 z_i^2 - |c|^2 are those of the scaled values.
        Means, SDs and the lookup table stay those of the unweighted calls.
    n_groups : optional number of LOCO groups (default: the largest
        group index plus one); a variant subset passes its panel's count so
        that group indices, and empty groups, stay those of the full panel
    moments : optional ``(mean, sd, projection, zz)`` rows of these
        variants from a LocoGenotypes over a panel that contains them, with the
        same ``Q``, ``row_scale`` and ``dtype`` (HRATT's stage-1 subset). They
        replace preparation, which saves one pass over the genotypes; the
        compiled preparation is per-variant, so they equal what it would give.
    readahead : bytes of read-ahead for memory-mapped two-bit storage, or
        None. When set and the calls are a ``numpy.memmap``, every sequential
        :meth:`slices` iteration advises the kernel to read the next
        ``readahead`` bytes while the current slice is decoded and to drop the
        mapping of the slices already passed, so resident file pages stay
        bounded by about one window whatever the number of variants.
    prefetch : ``"advise"`` (kernel read-ahead advice only) or ``"thread"``
        (a background thread reads the window into the page cache, so the
        decode's page faults do not wait for the disk); see
        :class:`mixmogam._stream.Prefetcher`. Values are unchanged either way.
    n_threads : positive integer, default 1
        Above one, prepare and decode independent variants with Numba
        workers. Preparation sums each variant's samples in order in every
        case, so all thread counts and both storage formats give the same
        values; without Numba (or for other array-like storage) NumPy
        prepares them, with its own reduction rounding.
    """

    def __init__(self, gt, groups, Q: Optional[np.ndarray] = None,
                 block: int = 4096, dtype=np.float32, n_threads: int = 1,
                 row_scale: Optional[np.ndarray] = None, n_groups: Optional[int] = None,
                 moments: Optional[tuple] = None, readahead: Optional[int] = None,
                 prefetch: str = "advise"):
        if (isinstance(n_threads, (int, np.integer))
                and not isinstance(n_threads, (bool, np.bool_)) and n_threads == 1):
            self.n_threads = 1
        else:
            # Keep optional parallel imports out of the default path. The
            # same validator as VB rejects unsupported requests before work.
            from mixmogam._standardize import _validate_n_threads
            self.n_threads = _validate_n_threads(n_threads)
        self.gt = gt
        self._genotypes = gt.G
        self._genotype_shape = getattr(gt.G, "shape", None)
        self._genotype_dtype = getattr(gt.G, "dtype", None)
        self.n = gt.n_samples
        self.m = gt.n_variants
        self.groups = np.array(groups, dtype=np.int64, copy=True)
        if self.groups.shape != (self.m,):
            raise ValueError("groups must have one entry per variant")
        self.n_groups = int(self.groups.max()) + 1 if self.m else 0
        if n_groups is not None:
            # A variant subset (HRATT's stage-1 model SNPs) keeps the LOCO
            # groups of the full panel, including groups it holds no variant of.
            if self.m and (self.groups.min() < 0 or self.n_groups > n_groups):
                raise ValueError("groups must lie in 0..n_groups-1")
            self.n_groups = int(n_groups)
        self.m_group = np.bincount(self.groups, minlength=self.n_groups).astype(np.float64)
        self.Q = np.zeros((self.n, 0)) if Q is None else np.array(Q, dtype=np.float64, copy=True)
        if self.Q.ndim != 2 or self.Q.shape[0] != self.n:
            raise ValueError("Q must be a two-dimensional array with one row per sample")
        self.Q = np.ascontiguousarray(self.Q)
        self.Q.flags.writeable = False
        self.dtype = np.dtype(dtype)
        self.row_scale = None
        if row_scale is not None:
            scale = np.array(row_scale, dtype=np.float64, copy=True)
            if (scale.shape != (self.n,) or not np.isfinite(scale).all()
                    or np.any(scale <= 0)):
                raise ValueError("row_scale must hold one finite positive value per sample")
            if not self.Q.shape[1]:
                raise ValueError("row_scale requires a covariate basis (at least the scaled intercept)")
            scale.flags.writeable = False
            self.row_scale = scale
            self._scale_store = scale.astype(self.dtype)  # applied to decoded rows
            self._Q_prepare = np.ascontiguousarray(self.Q * scale[:, None])  # Q'(s z) = (sQ)' z
            self._sq_weights = scale * scale
        # Compiled kernels read int8 arrays (memory-mapped or not) and
        # two-bit calls; other storage decodes through NumPy.
        self._compiled = HAS_NUMBA and isinstance(gt.G, (np.ndarray, PackedCalls))
        self._Qt = None  # Q' for compiled row projection, made on first use
        self.block = int(block)
        # blocks: (variant indices, group); each block is group-pure
        self._blocks = []
        for g in range(self.n_groups):
            idx = np.nonzero(self.groups == g)[0]
            for i in range(0, idx.size, self.block):
                self._blocks.append((idx[i : i + self.block], g))
        self.mean = np.zeros(self.m)
        self.sd = np.zeros(self.m)
        self._projection = np.zeros((self.m, self.Q.shape[1]))
        self.zz = np.zeros(self.m)
        self._readahead = None
        if moments is not None:
            mean, sd, projection, zz = (np.asarray(a, dtype=np.float64) for a in moments)
            if (mean.shape != (self.m,) or sd.shape != (self.m,) or zz.shape != (self.m,)
                    or projection.shape != self._projection.shape):
                raise ValueError("moments must hold (mean, sd, projection, zz) for every variant")
            self.mean[:], self.sd[:], self._projection[:], self.zz[:] = mean, sd, projection, zz
        else:
            if readahead is not None and self.set_readahead(readahead, prefetch):
                self._readahead.begin()
            for idx, _ in self._blocks:
                self._prepare(idx)
        for array in (self.mean, self.sd, self._projection, self.zz):
            array.flags.writeable = False
        self.trace = float(self.zz.sum()) / max(self.m, 1)
        # A Gram entry subtracts terms of order n. Once that costs half
        # the working precision, form the affected residuals directly.
        self._small_residual = None
        if self.Q.shape[1]:
            small = (self.zz > 0) & (self.zz <= _residual_cutoff(self.n, self.dtype))
            if small.any():
                self._small_residual = small
        # Lookup rows indexed by call & 3: the standardized values of calls
        # 0, 1 and 2 (float64 as in preparation, then storage rounding) and
        # 0 for a no-call (-1).
        divisor = np.where(self.sd > 0, self.sd, 1.0)
        self._lut = np.zeros((self.m, 4), dtype=self.dtype)
        self._lut[:, :3] = (np.arange(3.0)[None, :] - self.mean[:, None]) / divisor[:, None]
        if readahead is not None and self._readahead is None:  # moments were given
            self.set_readahead(readahead, prefetch)

    def set_readahead(self, window: Optional[int], prefetch: str = "advise") -> bool:
        """Advise read-ahead/drop-behind on memory-mapped two-bit calls for
        sequential passes (see ``readahead``); None turns it off. Returns
        whether the storage is a mapping it applies to."""
        from mixmogam._stream import Readahead

        self._readahead = None
        G = self.gt.G
        if window is None or not isinstance(G, PackedCalls):
            return False
        self._readahead = Readahead.for_array(G.data, int(window), prefetch=prefetch)
        return self._readahead is not None

    # ------------------------------------------------------------------
    def _check_source(self):
        if (self.gt.G is not self._genotypes
                or getattr(self.gt.G, "shape", None) != self._genotype_shape
                or getattr(self.gt.G, "dtype", None) != self._genotype_dtype):
            raise RuntimeError("genotype storage changed; construct a new LocoGenotypes object")

    def _tile_size(self):
        per_variant = 32 * max(self.n, 1) + 8 * self.Q.shape[1] + 128
        return min(256, max(1, _STANDARDIZE_WORK_BYTES // per_variant))

    def _prepare(self, idx: np.ndarray) -> None:
        """Moments, covariate coefficients and projected norms of ``idx``.

        Called-sample moments and the projection stay float64, in bounded
        variant tiles. The compiled kernel sums each variant sequentially,
        so every thread count prepares the same values.
        """
        self._check_source()
        scaled = self.row_scale is not None
        if self._compiled:
            from mixmogam._standardize import prepare_moments
            Q = self._Q_prepare if scaled else self.Q
            sq = self._sq_weights if scaled else None
            advise = getattr(self, "_readahead", None)
            for start in range(0, idx.size, 1024):
                take = idx[start : start + 1024]
                if advise is not None:
                    advise.at(take)
                (self.mean[take], self.sd[take], self._projection[take],
                 self.zz[take]) = prepare_moments(self.gt.G, take, Q, self.n_threads,
                                                  sq_weights=sq)
            # The compiled kernel subtracts two squared norms. Only where
            # cancellation threatens rank do we need the actual residuals.
            if not self.Q.shape[1]:
                return
            idx = idx[(self.sd[idx] > 0) & (self.zz[idx] <= _residual_cutoff(self.n, self.dtype))]
            if not idx.size:
                return
        tile = self._tile_size()
        for start in range(0, idx.size, tile):
            take = idx[start : start + tile]
            g = np.asarray(self.gt.G[:, take]).astype(np.float64)  # (n, k)
            ok = g != MISSING
            cnt = ok.sum(axis=0)
            g[~ok] = 0.0
            mean = g.sum(axis=0) / np.maximum(cnt, 1)
            g -= mean
            g[~ok] = 0.0
            sd = np.sqrt((g * g).sum(axis=0) / np.maximum(cnt, 1))
            del ok
            g /= np.where(sd > 0, sd, 1.0)
            Z = g.T
            if scaled:
                Z *= self.row_scale
            coefficients = Z @ self.Q
            self.mean[take], self.sd[take] = mean, sd
            self._projection[take] = coefficients
            self.zz[take] = _projected_norms(Z, self.Q, coefficients)

    def _decode(self, idx: np.ndarray, out: Optional[np.ndarray] = None,
                scaled: bool = True, start: int = 0, stop: Optional[int] = None,
                n_threads: Optional[int] = None) -> np.ndarray:
        """Unprojected standardized rows (k, stop - start) of ``idx`` for
        samples start:stop (default all), by table lookup (times the row
        scale, when there is one, unless ``scaled=False``). A float64 ``out``
        receives the storage-precision values widened, without a separate
        storage-precision copy. ``n_threads`` (default the object's) decodes
        in parallel; the values are the same."""
        from mixmogam._standardize import decode_table

        self._check_source()
        stop = self.n if stop is None else stop
        if out is None:
            out = np.empty((idx.size, stop - start), dtype=self.dtype)
        if idx.size:
            scale = scaled and self.row_scale is not None
            # Scaled values are rounded in the storage precision first.
            target = (np.empty(out.shape, dtype=self.dtype)
                      if scale and out.dtype != self.dtype else out)
            decode_table(self.gt.G, idx, self._lut[idx], target,
                         self.n_threads if n_threads is None else n_threads,
                         compiled=self._compiled, start=start)
            if scale:
                target *= self._scale_store[start:stop]
            if target is not out:
                out[:] = target
        return out

    def centred_calls(self, idx: np.ndarray, start: int = 0, stop: Optional[int] = None) -> np.ndarray:
        """Calls of ``idx`` less their called-sample means, no-calls 0, as
        float64 rows (k, stop - start) of samples start:stop: neither
        standardized, row-scaled nor rounded, so a variant constant on some
        samples, or equal to a covariate there, is exactly so."""
        from mixmogam._standardize import decode_table

        self._check_source()
        stop = self.n if stop is None else stop
        lut = np.zeros((idx.size, 4))
        lut[:, :3] = np.arange(3.0)[None, :] - self.mean[idx, None]
        return decode_table(self.gt.G, idx, lut, np.empty((idx.size, stop - start)),
                            self.n_threads, compiled=self._compiled, start=start)

    def _slice_rows(self, itemsize: Optional[int] = None) -> int:
        row = max(self.n * (self.dtype.itemsize if itemsize is None else itemsize), 1)
        floor = min(_MIN_SLICE_ROWS, max(1, _MIN_SLICE_BYTES_CAP // row))
        return max(1, min(max(_SLICE_BYTES // row, floor), _MAX_SLICE_BYTES // row))

    def slices(self, rows: Optional[int] = None):
        """Yield ``(variant_indices, group)``, at most ``rows`` per slice
        and within one block: the slices of :meth:`raw_slices`, undecoded."""
        rows = self._slice_rows() if rows is None else max(1, int(rows))
        advise = self._readahead
        if advise is not None:
            advise.begin()
        for idx, g in self._blocks:
            for start in range(0, idx.size, rows):
                take = idx[start : start + rows]
                if advise is not None:
                    advise.at(take)
                yield take, g

    def raw_slices(self, rows: Optional[int] = None, out: Optional[np.ndarray] = None):
        """Yield ``(variant_indices, group, z)``: unprojected standardized
        rows (k, n), at most ``rows`` per slice and within one block,
        decoded into one reused buffer valid until the next iteration: the
        leading rows of ``out``, a C-ordered (rows, n) array of the storage
        precision, when given (its other rows are left as they were)."""
        self._check_source()
        rows = self._slice_rows() if rows is None else max(1, int(rows))
        largest = max((idx.size for idx, _ in self._blocks), default=1)
        buffer = np.empty((min(rows, largest), self.n), dtype=self.dtype) if out is None else out
        for take, g in self.slices(rows):
            yield take, g, self._decode(take, out=buffer[: take.size])

    def wide_slices(self, rows: int):
        """:meth:`raw_slices` in float64: rows decoded straight to float64
        into one reused scratch buffer (overwritten on the next iteration, so
        callers may modify the yielded slice in place). The values are the
        storage-precision rows widened, without a storage-precision copy
        first."""
        self._check_source()
        rows = max(1, int(rows))
        largest = max((idx.size for idx, _ in self._blocks), default=1)
        buffer = np.empty((min(rows, largest), self.n))
        for take, g in self.slices(rows):
            yield take, g, self._decode(take, out=buffer[: take.size])

    def wide_tiles(self, idx: np.ndarray, samples: int, buffer: Optional[np.ndarray] = None):
        """Yield ``(start, stop, z)``: float64 unprojected standardized rows
        (k, stop - start) of variants ``idx`` for ``samples`` samples at a
        time, decoded straight into one reused buffer (valid until the next
        iteration; ``buffer``, a flat float64 array, when large enough). The
        values are the storage-precision rows widened, so products match
        those of widened :meth:`raw_slices` rows; no storage-precision copy
        is made first."""
        samples = max(1, min(int(samples), self.n))
        if buffer is None or buffer.size < idx.size * samples:
            buffer = np.empty(idx.size * samples)
        for start in range(0, self.n, samples):
            stop = min(start + samples, self.n)
            z = buffer[: idx.size * (stop - start)].reshape(idx.size, stop - start)
            yield start, stop, self._decode(idx, out=z, start=start, stop=stop)

    def gathered_tiles(self, idx: np.ndarray, rows: np.ndarray, samples: int,
                       buffer: Optional[np.ndarray] = None):
        """:meth:`wide_tiles` for the samples ``rows`` (int64 sample indices,
        in that order): yield ``(start, stop, z)``, the float64 rows (k,
        stop - start) of variants ``idx`` for samples rows[start:stop],
        gathered from those samples' calls alone. Each value is the one
        :meth:`wide_tiles` gives the same sample. Tiles hold at most
        ``samples`` samples and differ in size by at most one, so with
        ``samples`` >= 4 a tile has one sample only if ``rows`` has (NumPy
        sends one-row products through GEMV, which rounds apart from GEMM)."""
        from mixmogam._standardize import gather_table

        self._check_source()
        tiles = max(1, -(-rows.size // max(1, int(samples))))
        bounds = (rows.size * np.arange(tiles + 1) // tiles).tolist()
        width = -(-rows.size // tiles)
        if buffer is None or buffer.size < idx.size * width:
            buffer = np.empty(idx.size * width)
        lut = self._lut[idx]
        for start, stop in zip(bounds[:-1], bounds[1:]):
            take = rows[start:stop]
            z = buffer[: idx.size * (stop - start)].reshape(idx.size, stop - start)
            scale = None if self.row_scale is None else self._scale_store[take]
            yield start, stop, gather_table(self.gt.G, idx, lut, take, z, scale,
                                            compiled=self._compiled)

    def score_numerators(self, W: np.ndarray) -> Optional[np.ndarray]:
        """z_j' W[:, g_j] for every variant j (``W``: one column per LOCO
        group), with z_j the unprojected row :meth:`raw_slices` gives (row
        scale included), computed from the stored calls without decoding
        rows: one parallel read of the calls (``n_threads``). Equal to the
        product of the widened rows up to summation order. None when the
        storage has no compiled kernel (sample-major int8, other storage,
        no Numba); callers then decode."""
        from mixmogam._standardize import score_table

        self._check_source()
        G = self.gt.G
        if not (self._compiled and (isinstance(G, PackedCalls)
                                    or (G.ndim == 2 and G.strides[0] <= G.strides[1]))):
            return None
        Wt = np.ascontiguousarray(np.asarray(W, dtype=np.float64).T)
        scale = None if self.row_scale is None else self._scale_store
        out = np.empty(self.m)
        for idx, g in self.slices(self.block):
            part = np.empty(idx.size)
            if not score_table(G, idx, self._lut[idx], Wt[g], part, scale, self.n_threads):
                return None
            out[idx] = part
        return out

    def _project_into(self, idx: np.ndarray, z: np.ndarray, out: np.ndarray,
                      start: int = 0) -> np.ndarray:
        """out = z - c Q' for the rows of ``idx`` (``z`` holding samples
        start:start + z.shape[1]): float64 arithmetic, one storage rounding
        (``out`` may be ``z``).

        The q-term correction is summed elementwise in a fixed order, so a
        value does not depend on the tiling of rows or samples (BLAS would
        let the product shape change the rounding): compiled row by row with
        Numba, otherwise in bounded NumPy row tiles with the same operations.
        """
        q = self.Q.shape[1]
        if not q:
            if out is not z:
                out[:] = z
            return out
        stop = start + z.shape[1]
        if HAS_NUMBA and idx.size:
            from mixmogam._standardize import _project_rows
            if self._Qt is None:
                self._Qt = np.ascontiguousarray(self.Q.T)
            _project_rows(z, np.ascontiguousarray(self._projection[idx]), self._Qt[:, start:stop], out)
            return out
        Q = self.Q[start:stop]
        rows = max(1, _PROJECT_WORK_BYTES // (8 * max(Q.shape[0], 1)))
        for first in range(0, idx.size, rows):
            take = idx[first : first + rows]
            c = self._projection[take]
            corr = c[:, :1] * Q[:, 0]
            for k in range(1, q):
                corr += c[:, k : k + 1] * Q[:, k]
            out[first : first + take.size] = z[first : first + take.size] - corr
        return out

    def _projected64(self, idx, start=0, stop=None):
        """Project from the original calls, before any storage rounding."""
        z = self.centred_calls(idx, start, stop)
        z /= np.where(self.sd[idx] > 0, self.sd[idx], 1.0)[:, None]
        if self.row_scale is not None:
            z *= self.row_scale[start:stop]
        return self._project_into(idx, z, z, start)

    def _repair_rows(self, idx, out, start=0):
        """Replace cancellation-prone rows, including in sample tiles."""
        if self._small_residual is not None:
            which = np.flatnonzero(self._small_residual[idx])
            tile = self._tile_size()
            for first in range(0, which.size, tile):
                sel = which[first:first + tile]
                out[sel] = self._projected64(idx[sel], start, start + out.shape[1])
        return out

    def blocks(self):
        """Yield ``(variant_indices, group, Z_block)`` with projected Z (k, n)
        in the storage precision, one whole block at a time.

        For consumers that need projected rows themselves; the engines use
        :meth:`raw_slices` with sample-side projection instead.
        """
        self._check_source()
        for idx, g in self._blocks:
            out = np.empty((idx.size, self.n), dtype=self.dtype)
            self._project_into(idx, self._decode(idx, out=out), out)
            yield idx, g, self._repair_rows(idx, out)

    def rows(self, variant_idx: np.ndarray, start: int = 0, stop: Optional[int] = None) -> np.ndarray:
        """Projected rows (k, stop - start) of samples start:stop (default
        all) as float64, matching :meth:`blocks` except that near-zero
        residuals stay float64, preserving order and repeated indices; only the
        requested variants are decoded."""
        self._check_source()
        variant_idx = np.asarray(variant_idx)
        if variant_idx.ndim != 1 or (variant_idx.size and variant_idx.dtype.kind not in "iu"):
            raise ValueError("variant indices must be a one-dimensional integer array")
        if np.any(variant_idx < 0) or np.any(variant_idx >= self.m):
            raise IndexError("variant index out of range")
        variant_idx = variant_idx.astype(np.int64, copy=False)
        stop = self.n if stop is None else int(stop)
        if not 0 <= start <= stop <= self.n:
            raise IndexError("sample range out of bounds")
        out = np.empty((variant_idx.size, stop - start), dtype=np.float64)
        tile = self._tile_size()
        for first in range(0, variant_idx.size, tile):
            take = variant_idx[first : first + tile]
            z = self._decode(take, start=start, stop=stop)
            out[first : first + take.size] = self._project_into(take, z, z, start=start)
        return self._repair_rows(variant_idx, out, start)

    # ------------------------------------------------------------------
    def _products(self, P: np.ndarray, col_group: Optional[np.ndarray],
                  weights: Optional[np.ndarray], dtype=None):
        """Total (and, with ``col_group``, own-group) sums of Z' W Z P.

        Z P = z P~ with P~ = (I - QQ') P, and the sums of Z' t are the
        projection of the sums of z' t: covariates leave the n x c operands
        instead of every variant. Columns are processed sorted by group, so
        a slice adds to one contiguous run of own-group columns, and the
        per-slice products reuse two buffers. Memory is O(n * columns) plus
        one slice; float64 products of narrower storage (``dtype``) decode
        float64 slices of the same size in bytes instead.
        """
        dtype = self.dtype if dtype is None else np.dtype(dtype)
        if dtype not in (self.dtype, np.float64):
            raise ValueError("dtype must be the storage precision or float64")
        Pt = self.project(np.asarray(P, dtype=np.float64))
        order = None
        if col_group is not None:
            order = np.argsort(col_group, kind="stable")
            Pt = Pt[:, order]
            bounds = np.searchsorted(col_group[order], np.arange(self.n_groups + 1))
        Pt = Pt.astype(dtype)
        n, c = Pt.shape
        total = np.zeros((n, c))
        own = None if col_group is None else np.zeros((n, c))
        if dtype == self.dtype:
            rows, slices = self._slice_rows(), self.raw_slices()
        else:
            rows = self._slice_rows(8)
            slices = self.wide_slices(rows)
        T = np.empty((min(rows, max(self.m, 1)), c), dtype=dtype)
        contrib = np.empty((n, c), dtype=dtype)
        for idx, g, z in slices:
            Tk = np.matmul(z, Pt, out=T[: idx.size])
            if weights is not None:
                Tk *= weights[idx, None].astype(dtype)
            np.matmul(z.T, Tk, out=contrib)
            total += contrib
            if own is not None and bounds[g + 1] > bounds[g]:
                own[:, bounds[g] : bounds[g + 1]] += contrib[:, bounds[g] : bounds[g + 1]]
        total = self.project(total)
        if own is None:
            return total
        inverse = np.empty_like(order)
        inverse[order] = np.arange(c)
        return total[:, inverse], self.project(own)[:, inverse]

    def matmul(self, P: np.ndarray, weights: Optional[np.ndarray] = None,
               dtype=None) -> np.ndarray:
        """K P with K = Z' W Z / sum(W) over all variants (W = 1 by default).

        The products run in the storage precision unless ``dtype=np.float64``
        (a residual check) widens them."""
        vec = np.ndim(P) == 1
        P2 = np.asarray(P, dtype=np.float64).reshape(self.n, -1)
        out = self._products(P2, None, weights, dtype)
        out /= self.m if weights is None else float(np.sum(weights))
        return out[:, 0] if vec else out

    def matmul_loco(self, P: np.ndarray, col_group: np.ndarray,
                    weights: Optional[np.ndarray] = None, dtype=None) -> np.ndarray:
        """Column r of the result is K_{-g} P[:, r] with g = col_group[r].

        The products run in the storage precision unless ``dtype=np.float64``
        (a residual check) widens them."""
        P = np.asarray(P, dtype=np.float64)
        col_group = np.asarray(col_group, dtype=np.int64)
        total, own = self._products(P, col_group, weights, dtype)
        if weights is None:
            denom = self.m - self.m_group[col_group]
        else:
            wg = np.bincount(self.groups, weights=weights, minlength=self.n_groups)
            denom = float(np.sum(weights)) - wg[col_group]
        return (total - own) / denom[None, :]

    def project(self, v: np.ndarray) -> np.ndarray:
        """Remove the covariate space from a vector or matrix of samples."""
        v = np.asarray(v, dtype=np.float64)
        if not self.Q.shape[1]:
            return v - v.mean(axis=0)
        return v - self.Q @ (self.Q.T @ v)
