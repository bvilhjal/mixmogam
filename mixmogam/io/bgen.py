"""Diploid BGEN records: explicit probability-threshold hard calls, or
expected dosages for HRATT's step 2."""

from __future__ import annotations

from contextlib import ExitStack, contextmanager
from hashlib import blake2b
from pathlib import Path
import os
import struct
from tempfile import TemporaryDirectory
from threading import Lock
import warnings
import zlib

import numpy as np

from mixmogam.genotypes import Dosages, Genotypes
from ._hardcalls import (allocate_calls, allocate_metadata, set_metadata,
                         store_calls, validate_samples, variant_limit, block_variants)

__all__ = ["read_bgen", "iter_bgen", "iter_bgen_dosages"]
_READ_BYTES = 8 * 1024**2
# Probability bytes per read of iter_bgen_dosages (three float64 per call).
_DOSAGE_READ_BYTES = 256 * 1024**2
_BGEN_OPEN_LOCK = Lock()


def _header(path):
    with open(path, "rb") as fh:
        data = fh.read(20)
        if len(data) != 20:
            raise ValueError("truncated BGEN header")
        offset, length, m, n, magic = struct.unpack("<IIII4s", data)
        if magic not in (b"bgen", b"\0\0\0\0") or length < 20 or offset < length:
            raise ValueError("invalid BGEN header")
        fh.seek(length)
        data = fh.read(4)
        if len(data) != 4:
            raise ValueError("truncated BGEN flags")
        flags, = struct.unpack("<I", data)
        if (flags >> 2) & 15 != 2:
            raise ValueError("only BGEN layout 2 (v1.2/v1.3) is supported")
        # cbgen's layout-2 decoder assumes compressed blocks; uncompressed
        # input can return a null native genotype pointer and crash upstream.
        if flags & 3 not in (1, 2):
            raise ValueError("BGEN requires zlib or Zstandard compression; recompress uncompressed input")
    return n, m, bool(flags & (1 << 31)), length + 4, offset + 4, flags & 3


def _sample_file(path, n):
    """Oxford IDs: ID_2 is the individual ID; the v2 dialect uses ID."""
    samples = np.empty(n, dtype=object)
    with open(path, encoding="utf-8") as fh:
        header, types = fh.readline().split(), fh.readline().split()
        name = "ID_2" if "ID_2" in header else "ID" if "ID" in header else None
        if name is None or len(types) != len(header) or header.count(name) != 1:
            raise ValueError("sample file requires Oxford ID_1/ID_2 or ID header and type row")
        index = header.index(name)
        if types[index] != "0":
            raise ValueError("Oxford sample ID column must have type 0")
        seen = 0
        for line in fh:
            if not line.strip():
                continue
            fields = line.split()
            if seen >= n or len(fields) != len(header):
                raise ValueError("BGEN/sample file sample count or column mismatch")
            samples[seen] = fields[index]
            seen += 1
        if seen != n:
            raise ValueError("BGEN/sample file sample count mismatch")
    return validate_samples(samples)


def _warn_sample_override(samples, embedded):
    if not np.array_equal(samples, embedded):
        warnings.warn("Oxford sample file IDs disagree with embedded BGEN IDs; using the Oxford IDs",
                      UserWarning, stacklevel=3)


def _check_probabilities(probabilities, missing, ploidy):
    if probabilities.ndim != 3 or probabilities.shape[2] != 3:
        raise ValueError("BGEN requires three probabilities per diploid biallelic genotype")
    shape = probabilities.shape[:2]
    if missing.shape != shape or ploidy.shape != shape:
        raise ValueError("BGEN probability, missingness and ploidy dimensions disagree")
    if np.any(ploidy != 2):
        raise ValueError("BGEN contains non-diploid genotypes (including missing calls)")
    # Missingness is an explicit BGEN bit, not a consequence of malformed
    # probabilities. Only marked rows may contain NaNs or zero vectors.
    observed = ~missing
    bad = (~np.isfinite(probabilities).all(axis=2)
           | np.any((probabilities < 0) | (probabilities > 1), axis=2)
           | ~np.isclose(probabilities.sum(axis=2), 1.0, rtol=0, atol=1e-6))
    if np.any(observed & bad):
        raise ValueError("BGEN contains malformed nonmissing genotype probabilities")


def _hard_calls(probabilities, missing, ploidy, threshold):
    _check_probabilities(probabilities, missing, ploidy)
    best = probabilities.argmax(axis=2).astype(np.int8)
    confidence = probabilities.max(axis=2)
    best[missing | (confidence < threshold)] = -1
    return best


def _dosages(probabilities, missing, ploidy):
    """Expected counts of the second allele, p(AB) + 2 p(BB); NaN when missing."""
    _check_probabilities(probabilities, missing, ploidy)
    dosage = probabilities[:, :, 1] + 2.0 * probabilities[:, :, 2]
    dosage[missing] = np.nan
    return dosage


def _file_stamp(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _cache_directory():
    root = os.environ.get("XDG_CACHE_HOME") or os.environ.get("LOCALAPPDATA")
    return (Path(root) if root else Path.home() / ".cache") / "mixmogam" / "bgen"


@contextmanager
def _checked_reader(path, sample_path, limit, *, metadata=True, warn_sample_override=True):
    """Open the upstream reader and check its source before returning any calls."""
    try:
        from bgen_reader import open_bgen
    except ImportError as exc:
        _header(path)
        raise ImportError("BGEN input requires the optional package bgen-reader") from exc
    with ExitStack() as stack:
        # Upstream changes the working directory during first-use indexing.
        with _BGEN_OPEN_LOCK:
            path = Path(path).absolute()
            stamp = _file_stamp(path)
            header = _header(path)
            n, total, embedded, *_ = header
            if sample_path is None and not embedded:
                raise ValueError("BGEN has no sample identifiers; supply sample_path explicitly")
            samples = None if sample_path is None else _sample_file(sample_path, n)

            def check_source():
                if _file_stamp(path) != stamp:
                    raise ValueError(f"{path}: BGEN source changed during reading")

            check_source()
            cache = _cache_directory()
            cache.mkdir(parents=True, mode=0o700, exist_ok=True)
            key = blake2b(repr((str(path), stamp, header)).encode(), digest_size=20).hexdigest()
            index = cache / f"{key}.metadata2.mmm"
            options = dict(allow_complex=True, verbose=False)
            reader = None
            if not index.exists():
                # The upstream writer uses a fixed .temp name derived from
                # its target. Build in a private directory on the same volume.
                with TemporaryDirectory(dir=cache) as tmp:
                    staged = Path(tmp) / index.name
                    opened = open_bgen(path, metadata_filepath=staged, **options)
                    if staged.exists():
                        with opened:
                            check_source()
                        # Preserve upstream's freshness check even for future mtime.
                        t = max(staged.stat().st_mtime_ns, stamp[3])
                        os.utime(staged, ns=(t, t))
                        os.replace(staged, index)
                    else:
                        reader = stack.enter_context(opened)
            if reader is None:
                reader = stack.enter_context(open_bgen(path, metadata_filepath=index, **options))
            check_source()

        if reader.nsamples != n or reader.nvariants != total:
            raise ValueError("BGEN header/reader dimension mismatch")
        if samples is None:
            samples = validate_samples(reader.samples.copy())
        elif embedded and warn_sample_override:
            _warn_sample_override(samples, reader.samples)
        if len(samples) != n:
            raise ValueError("BGEN sample count mismatch")
        m = total if limit is None else min(total, limit)
        meta = _metadata(reader, 0, m) if metadata else None

        def read_block(start, stop):
            check_source()
            block = reader.read((slice(None), slice(start, stop)), dtype=np.float64,
                                max_combinations=3, return_missings=True, return_ploidies=True,
                                num_threads=1)
            check_source()
            if block[0].shape[:2] != (n, stop - start):
                raise ValueError("BGEN reader returned an unexpected block shape")
            return block

        yield reader, samples, n, m, meta, read_block


def _metadata(reader, start, stop):
    if np.any(reader.nalleles[start:stop] != 2):
        raise ValueError("BGEN contains multiallelic records; only biallelic records are supported")
    if np.any(reader.phased[start:stop]):
        raise ValueError("phased BGEN probabilities are unsupported; use unphased diploid probabilities")
    if np.any(reader.ncombinations[start:stop] != 3):
        raise ValueError("BGEN contains non-diploid probability records")
    meta = allocate_metadata(stop - start)
    for j in range(start, stop):
        alleles = reader.allele_ids[j].split(",")
        if len(alleles) != 2:
            raise ValueError("BGEN allele labels disagree with biallelic metadata")
        set_metadata(meta, j - start, str(reader.chromosomes[j]), reader.positions[j],
                     str(reader.ids[j]), alleles[0], alleles[1])
    return meta


def iter_bgen_dosages(path, *, sample_path=None, chunk_variants=None, max_variants=None,
                     chunk_bytes=_DOSAGE_READ_BYTES, backend="auto"):
    """Yield :class:`~mixmogam.genotypes.Dosages` blocks of a BGEN file:
    expected counts of the second listed allele, p(AB) + 2 p(BB), NaN where
    the record marks a call missing, in file order.

    The input contract and checks are those of :func:`read_bgen` (layout 2,
    compressed, unphased diploid biallelic records; real or Oxford sample
    IDs). Byte-aligned 8- and 16-bit probabilities are decoded directly.
    Other precisions use bgen-reader from that variant onward. Select
    backend="reader" to use bgen-reader throughout. The byte budget covers
    the dosage tile, or the probability tile for the reader backend. Sample
    metadata and a variant's compressed and decoded payloads also occupy memory.
    chunk_variants explicitly sets the tile width. For
    HRATT's step 2 (:func:`mixmogam.steps.hratt_step2`), which tests
    dosages directly instead of thresholded hard calls.
    """
    limit = variant_limit(max_variants)
    block_variants(1, chunk_bytes)
    if (chunk_variants is not None and (isinstance(chunk_variants, (bool, np.bool_))
            or not isinstance(chunk_variants, (int, np.integer)) or chunk_variants < 1)):
        raise ValueError("chunk_variants must be a positive integer")
    if backend not in ("auto", "reader"):
        raise ValueError("dosage backend must be 'auto' or 'reader'")
    if backend == "auto":
        yield from _native_dosages(path, sample_path, limit, chunk_variants, chunk_bytes)
    else:
        yield from _reader_dosages(path, sample_path, limit, chunk_variants, chunk_bytes)


def _reader_dosages(path, sample_path, limit, chunk_variants, chunk_bytes, first=0, *,
                    warn_sample_override=True):
    with _checked_reader(path, sample_path, limit, metadata=False,
                         warn_sample_override=warn_sample_override) as (reader, samples, n, m, _, read_block):
        step = (block_variants(n, chunk_bytes, bytes_per_call=24) if chunk_variants is None
                else int(chunk_variants))
        for start in range(first, m, step):
            stop = min(start + step, m)
            meta = _metadata(reader, start, stop)
            probabilities, missing, ploidy = read_block(start, stop)
            values = _dosages(probabilities, missing, ploidy)
            del probabilities, missing, ploidy
            yield Dosages._from_validated(values, sample_ids=samples, **meta)
            del values, meta


def _exact_read(fh, size, end):
    if size < 0 or size > end - fh.tell():
        raise ValueError("truncated BGEN record")
    data = fh.read(size)
    if len(data) != size:
        raise ValueError("truncated BGEN record")
    return data


def _string(fh, width, end):
    size = int.from_bytes(_exact_read(fh, width, end), "little")
    return _exact_read(fh, size, end).decode("utf-8")


def _decompressor(compression):
    if compression == 1:
        factory, error = zlib.decompressobj, zlib.error
    else:
        try:
            from compression.zstd import ZstdDecompressor, ZstdError
            factory, error = ZstdDecompressor, ZstdError
        except ImportError:
            try:
                import zstandard
            except ImportError:
                return None  # use bgen-reader's native Zstandard library

            def decompress(data, size):
                try:
                    frame = zstandard.frame_content_size(data)
                    if frame >= 0 and frame != size:
                        raise ValueError("BGEN Zstandard frame size disagrees with its record")
                    return zstandard.ZstdDecompressor().decompress(data, max_output_size=size,
                                                                   allow_extra_data=False)
                except zstandard.ZstdError as exc:
                    raise ValueError("invalid compressed BGEN block") from exc
            return decompress

    def decompress(data, size):
        decoder = factory()
        try:
            result = decoder.decompress(data, size + 1)
        except error as exc:
            raise ValueError("invalid compressed BGEN block") from exc
        if not decoder.eof or decoder.unused_data:
            raise ValueError("invalid compressed BGEN block")
        return result
    return decompress


def _integer_dosages(raw, n, out):
    """Two stored integers per diploid sample. The last probability is implicit."""
    if len(raw) < n + 10:
        raise ValueError("truncated BGEN genotype block")
    count, alleles, low, high = struct.unpack_from("<IHBB", raw)
    if count != n or alleles != 2:
        raise ValueError("BGEN genotype sample or allele count mismatch")
    flags = np.frombuffer(raw, np.uint8, count=n, offset=8)
    if low != 2 or high != 2 or np.any((flags & 63) != 2):
        raise ValueError("BGEN contains non-diploid genotypes (including missing calls)")
    phased, bits = raw[8 + n:10 + n]
    if phased:
        raise ValueError("phased BGEN probabilities are unsupported")
    if not 1 <= bits <= 32 or len(raw) != n + 10 + (2 * n * bits + 7) // 8:
        raise ValueError("invalid BGEN probability width or block length")
    if bits not in (8, 16):
        return False
    pairs = np.frombuffer(raw, np.uint8 if bits == 8 else "<u2", count=2 * n, offset=10 + n)
    denom = (1 << bits) - 1
    aa, ab = pairs[::2], pairs[1::2]
    missing = (flags & 128) != 0
    # Widen before adding. The numerator 2*(denom-aa-ab)+ab is exact.
    other = np.subtract(denom, aa, dtype=np.int32)
    other -= ab
    if np.any((other < 0) & ~missing):
        raise ValueError("BGEN contains malformed nonmissing genotype probabilities")
    other *= 2
    other += ab
    np.divide(other, denom, out=out)
    out[missing] = np.nan
    return True


def _native_dosages(path, sample_path, limit, chunk_variants, chunk_bytes):
    n, total, embedded, header_end, first, compression = _header(path)
    decode = _decompressor(compression)
    if decode is None:
        yield from _reader_dosages(path, sample_path, limit, chunk_variants, chunk_bytes)
        return
    m = total if limit is None else min(total, limit)
    step = chunk_variants or block_variants(n, chunk_bytes, bytes_per_call=8)
    with open(path, "rb") as fh:
        st0 = os.fstat(fh.fileno())
        end = st0.st_size
        if first > end:
            raise ValueError("truncated BGEN header or sample block")
        if embedded:
            fh.seek(header_end)
            length, count = struct.unpack("<II", _exact_read(fh, 8, first))
            sample_end = header_end + length
            if count != n or length < 8 + 2 * n or sample_end > first:
                raise ValueError("invalid BGEN sample identifiers block")
            embedded_ids = [_string(fh, 2, sample_end) for _ in range(n)]
            if fh.tell() != sample_end:
                raise ValueError("BGEN sample block length mismatch")
        if sample_path is not None:
            samples = _sample_file(sample_path, n)
            if embedded:
                _warn_sample_override(samples, embedded_ids)
        elif embedded:
            samples = validate_samples(embedded_ids)
        else:
            raise ValueError("BGEN has no sample identifiers; supply sample_path explicitly")
        fh.seek(first)
        for start in range(0, m, step):
            width = min(step, m - start)
            meta = allocate_metadata(width)
            values = np.empty((n, width), dtype=np.float64, order="F")
            for j in range(width):
                variant = _string(fh, 2, end)
                _string(fh, 2, end)  # separate rsID
                chrom = _string(fh, 2, end)
                pos, alleles = struct.unpack("<IH", _exact_read(fh, 6, end))
                if alleles != 2:
                    raise ValueError("BGEN contains multiallelic records")
                ref, alt = _string(fh, 4, end), _string(fh, 4, end)
                if "," in ref or "," in alt:
                    raise ValueError("BGEN allele labels disagree with biallelic metadata")
                set_metadata(meta, j, chrom, pos, variant, ref, alt)
                compressed, size = struct.unpack("<II", _exact_read(fh, 8, end))
                if not n + 10 <= size <= 9 * n + 10:
                    raise ValueError("invalid BGEN diploid genotype block size")
                raw = decode(_exact_read(fh, compressed - 4, end), size)
                if len(raw) != size:
                    raise ValueError("BGEN decompressed length mismatch")
                if not _integer_dosages(raw, n, values[:, j]):
                    if j:
                        yield Dosages._from_validated(values[:, :j], sample_ids=samples,
                                      **{k: v[:j] for k, v in meta.items()})
                    del values, meta, raw
                    st1 = os.stat(path)
                    if (st1.st_dev, st1.st_ino, st1.st_size, st1.st_mtime_ns) != (
                            st0.st_dev, st0.st_ino, st0.st_size, st0.st_mtime_ns):
                        raise ValueError("BGEN file changed during iteration")
                    yield from _reader_dosages(path, sample_path, limit, chunk_variants,
                                               chunk_bytes, first=start + j, warn_sample_override=False)
                    return
                del raw
            yield Dosages._from_validated(values, sample_ids=samples, **meta)
            del values, meta


def _threshold(hard_call_threshold):
    if (isinstance(hard_call_threshold, (bool, np.bool_))
            or not np.isscalar(hard_call_threshold)):
        raise ValueError("hard_call_threshold must lie in (0.5, 1]")
    try:
        threshold = float(hard_call_threshold)
    except (TypeError, ValueError) as exc:
        raise ValueError("hard_call_threshold must lie in (0.5, 1]") from exc
    if not np.isfinite(threshold) or not 0.5 < threshold <= 1:
        raise ValueError("hard_call_threshold must lie in (0.5, 1]")
    return threshold


def iter_bgen(path, *, hard_call_threshold, packed=True, sample_path=None,
              chunk_bytes=64 * 1024**2, max_variants=None):
    """Yield bounded hard-call blocks, using read_bgen's explicit threshold.

    The byte budget covers probabilities, masks and conversion scratch,
    with one complete variant as the minimum. The upstream file index is
    separate; mixmogam metadata is built per block. Close on early exit.
    """
    limit = variant_limit(max_variants)
    threshold = _threshold(hard_call_threshold)
    block_variants(1, chunk_bytes)
    with _checked_reader(path, sample_path, limit, metadata=False) as (reader, samples, n, m, _, read_block):
        step = block_variants(n, chunk_bytes, bytes_per_call=64)
        for start in range(0, m, step):
            stop = min(start + step, m)
            meta = _metadata(reader, start, stop)
            probabilities, missing, ploidy = read_block(start, stop)
            calls = _hard_calls(probabilities, missing, ploidy, threshold)
            del probabilities, missing, ploidy
            if packed:
                from mixmogam._packed import PackedCalls
                calls = PackedCalls.pack(calls)
            else:
                calls = np.asfortranarray(calls)
            yield Genotypes._from_validated(calls, sample_ids=samples, **meta)
            del calls, meta


def read_bgen(path, *, hard_call_threshold, packed=False, sample_path=None, max_variants=None):
    """Read compressed, unphased diploid biallelic BGEN via ``bgen_reader``.

    ``hard_call_threshold`` is required and must lie in (0.5, 1]. The
    highest-probability genotype is called only when its probability is
    at least this value; otherwise the call is -1. No expected dosage is
    calculated or rounded. Malformed nonmissing probability rows raise.

    Counts the SECOND allele in BGEN's ordered allele list (``allele1`` in
    the returned container); the first is ``allele2``. These labels do not
    establish REF/ALT orientation. ``variant_ids`` preserves BGEN's variant
    identifier, not its separate rsID field. Labels and order are retained.

    Embedded sample IDs are required unless ``sample_path`` supplies an
    Oxford sample file (ID_2, or ID in the v2 dialect), in BGEN row order.
    A supplied sample file takes precedence and warns on disagreement.
    Layout 2 with zlib or Zstandard compression is required; uncompressed
    input is rejected before entering the native decoder. Phased,
    multiallelic and non-diploid records are rejected, including
    non-diploid missing calls. ``max_variants`` selects a prefix.

    Probability blocks target 8 MiB of working storage, with one variant
    as the minimum; no panel-sized float copy is made. The upstream reader
    builds a memory-mapped index in the user's cache directory per source
    identity. First use scans all variants to verify mixed ploidy/allele
    counts even when a prefix is requested.
    """
    limit = variant_limit(max_variants)
    threshold = _threshold(hard_call_threshold)
    with _checked_reader(path, sample_path, limit) as (_, samples, n, m, meta, read_block):
        out = allocate_calls(n, m, packed)
        # Budget probabilities, library masks, reductions and packing scratch.
        step = max(1, _READ_BYTES // max(64 * n, 1))
        for start in range(0, m, step):
            stop = min(start + step, m)
            probabilities, missing, ploidy = read_block(start, stop)
            calls = _hard_calls(probabilities, missing, ploidy, threshold)
            store_calls(out, start, calls)
            del probabilities, missing, ploidy, calls
    return Genotypes(out, sample_ids=samples, **meta)
