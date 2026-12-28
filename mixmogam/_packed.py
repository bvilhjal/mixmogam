"""Hard calls stored two bits each, in PLINK's variant-major bed layout.

:class:`PackedCalls` stands in for the (samples, variants) int8 call matrix
of :class:`~mixmogam.genotypes.Genotypes` at a quarter of its size, in
memory or in a memory-mapped bed file. Indexing decodes the requested calls,
so readers of column blocks need no change; :class:`~mixmogam._loco.
LocoGenotypes` reads the codes directly. Each variant's samples occupy
``ceil(n / 4)`` bytes, sample ``i`` in bits ``2 (i % 4)`` and up, coded as in
PLINK with BIM allele A1 counted: 0 = A1/A1 (2), 1 = missing, 2 = A1/A2 (1),
3 = A2/A2 (0). Unused bits of a variant's last byte are zero.
"""

from __future__ import annotations

import os

import numpy as np

from mixmogam._fast import HAS_NUMBA

if HAS_NUMBA:
    from numba import njit, prange
else:
    prange = range

__all__ = ["PackedCalls"]

# Call of each two-bit code, and the code of each call indexed by call & 3
# (a no-call, -1, indexes 3).
CODE_CALLS = np.array([2, -1, 1, 0], dtype=np.int8)
CALL_CODES = np.array([3, 2, 0, 1], dtype=np.uint8)
_SHIFTS = np.array([0, 2, 4, 6], dtype=np.uint8)
_BYTE_CALLS = CODE_CALLS[(np.arange(256, dtype=np.uint8)[:, None] >> _SHIFTS) & 3]
# Called count plus dosage sum << 32 of each byte, for 1..4 valid samples.
# The explicit valid-slot row ignores arbitrary bits beyond n_samples.
_BYTE_QC = np.zeros((5, 256), dtype=np.int64)
for _valid in range(1, 5):
    for _byte in range(256):
        for _slot in range(_valid):
            _call = CODE_CALLS[(_byte >> (2 * _slot)) & 3]
            if _call >= 0:
                _BYTE_QC[_valid, _byte] += 1 + (int(_call) << 32)
# Bytes summed before the two fields of _BYTE_QC are split: at most 4 calls
# and a dosage of 8 per byte keep both below 2**32, the shifted one below 2**63.
_QC_SEGMENT_BYTES = 1 << 27
# Decoded or packed calls per NumPy chunk.
_CHUNK_CALLS = 1 << 24
# Bytes of source rows per chunk when a mapped panel's samples are
# repacked to a file.
_SPILL_BYTES = 64 * 1024**2


def _file_stamp(stat):
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _map_readonly(fh, offset, shape, *, stat=None):
    """Record the file identity from the same descriptor as the mapping."""
    stat = os.fstat(fh.fileno()) if stat is None else stat
    data = np.memmap(fh, dtype=np.uint8, mode="r", offset=offset, shape=shape)
    data._mixmogam_file_stamp = _file_stamp(stat)
    return data


def _decode_columns_compiled(data, idx, n_samples, out):
    """Decode packed rows directly, without a four-byte-per-call scratch."""
    full = n_samples // 4
    for r in range(idx.size):
        source = data[idx[r]]
        for b in range(full):
            byte = source[b]
            for slot in range(4):
                out[r, 4 * b + slot] = _BYTE_CALLS[byte, slot]
        for i in range(4 * full, n_samples):
            out[r, i] = _BYTE_CALLS[source[full], i & 3]


def _pack_compiled(G, data, sample_major):
    """Pack validated int8 calls, assigning each output byte once."""
    n, m = G.shape
    nb = data.shape[1]
    if sample_major:
        for b in range(nb):
            i = 4 * b
            for j in range(m):
                byte = CALL_CODES[G[i, j] & 3]
                if i + 1 < n:
                    byte |= CALL_CODES[G[i + 1, j] & 3] << 2
                if i + 2 < n:
                    byte |= CALL_CODES[G[i + 2, j] & 3] << 4
                if i + 3 < n:
                    byte |= CALL_CODES[G[i + 3, j] & 3] << 6
                data[j, b] = byte
    else:
        for j in range(m):
            for b in range(nb):
                i = 4 * b
                byte = CALL_CODES[G[i, j] & 3]
                if i + 1 < n:
                    byte |= CALL_CODES[G[i + 1, j] & 3] << 2
                if i + 2 < n:
                    byte |= CALL_CODES[G[i + 2, j] & 3] << 4
                if i + 3 < n:
                    byte |= CALL_CODES[G[i + 3, j] & 3] << 6
                data[j, b] = byte


def _take_samples_compiled(data, rows, out):
    """Gather sample codes directly into new packed variant rows."""
    for j in range(out.shape[0]):
        for b in range(out.shape[1]):
            byte = 0
            for slot in range(4):
                r = 4 * b + slot
                if r < rows.size:
                    old = rows[r]
                    code = (data[j, old // 4] >> (2 * (old % 4))) & 3
                    byte |= code << (2 * slot)
            out[j, b] = byte


def _take_samples_parallel(data, rows, out):
    """:func:`_take_samples_compiled` with Numba workers over variants."""
    for j in prange(out.shape[0]):
        for b in range(out.shape[1]):
            byte = 0
            for slot in range(4):
                r = 4 * b + slot
                if r < rows.size:
                    old = rows[r]
                    code = (data[j, old // 4] >> (2 * (old % 4))) & 3
                    byte |= code << (2 * slot)
            out[j, b] = byte


def _qc_compiled(data, idx, n_samples, segment, called, twice_ac):
    """Called count and summed dosage from one lookup per packed byte."""
    valid = (n_samples - 1) % 4 + 1
    for r in range(idx.size):
        source = data[idx[r]]
        full = source.size - 1
        for start in range(0, full, segment):
            acc = 0
            for b in range(start, min(start + segment, full)):
                acc += _BYTE_QC[4, source[b]]
            called[r] += acc & 0xFFFFFFFF
            twice_ac[r] += acc >> 32
        acc = _BYTE_QC[valid, source[full]]
        called[r] += acc & 0xFFFFFFFF
        twice_ac[r] += acc >> 32


if HAS_NUMBA:
    _decode_columns_compiled = njit(cache=True, nogil=True)(_decode_columns_compiled)
    _pack_compiled = njit(cache=True)(_pack_compiled)
    _take_samples_compiled = njit(cache=True)(_take_samples_compiled)
    _take_samples_parallel = njit(parallel=True, cache=True)(_take_samples_parallel)
    _qc_compiled = njit(cache=True)(_qc_compiled)


def _column_indices(key, m):
    if isinstance(key, slice):
        return np.arange(*key.indices(m), dtype=np.int64)
    idx = np.asarray(key)
    if idx.dtype == bool:
        if idx.shape != (m,):
            raise IndexError("boolean variant index must have one entry per variant")
        return np.flatnonzero(idx)
    if idx.ndim > 1 or (idx.size and idx.dtype.kind not in "iu"):
        raise IndexError("variants must be selected by an integer, a slice or a one-dimensional index")
    idx = idx.astype(np.int64, copy=False)
    if np.any(idx < -m) or np.any(idx >= m):
        raise IndexError("variant index out of range")
    return np.where(idx < 0, idx + m, idx)


def _sample_indices(key, n):
    """Like arange(n)[key], without building the full range for a subset."""
    if isinstance(key, slice):
        return np.arange(*key.indices(n), dtype=np.int64)
    idx = np.asarray(key)
    if idx.dtype == bool and idx.shape == (n,):
        return np.flatnonzero(idx)
    if idx.dtype.kind not in "iu":
        if isinstance(key, list) and not key:
            return np.empty(0, dtype=np.int64)
        return np.arange(n, dtype=np.int64)[key]  # newaxis, ellipsis or invalid index
    if idx.dtype.kind == "u":
        if idx.size and int(idx.max()) >= n:
            raise IndexError("sample index out of range")
        return idx.astype(np.int64, copy=False)
    idx = idx.astype(np.int64, copy=False)
    low = idx.min(initial=0)
    if low < -n or idx.max(initial=-1) >= n:
        raise IndexError("sample index out of range")
    return np.where(idx < 0, idx + n, idx) if low < 0 else idx


class PackedCalls:
    """Two-bit hard calls standing in for an (n_samples, n_variants) int8 array.

    Parameters
    ----------
    data : (n_variants, ceil(n_samples / 4)) uint8 bed rows, e.g. a
        ``numpy.memmap`` of a bed file after its three-byte header
    n_samples : number of samples
    """

    dtype = np.dtype(np.int8)
    ndim = 2

    def __init__(self, data, n_samples: int):
        data = data if isinstance(data, np.memmap) else np.asarray(data)
        if not isinstance(n_samples, (int, np.integer)):
            raise ValueError("packed calls need an integer sample count")
        n_samples = int(n_samples)
        if (data.dtype != np.uint8 or data.ndim != 2
                or n_samples < 0 or data.shape[1] != (n_samples + 3) // 4):
            raise ValueError("packed calls need (variants, ceil(samples / 4)) uint8 rows")
        if not data.flags.c_contiguous:
            raise ValueError("packed rows must be C-contiguous")
        self.data = data
        self.shape = (n_samples, data.shape[0])

    # ------------------------------------------------------------------
    @classmethod
    def pack(cls, G) -> "PackedCalls":
        """Pack validated int8 calls (0/1/2, -1 missing) of shape (n, m)."""
        G = np.asarray(G)
        n, m = G.shape
        nb = (n + 3) // 4
        if HAS_NUMBA and G.dtype == np.int8:
            data = np.empty((m, nb), dtype=np.uint8)
            sample_major = G.strides[0] > G.strides[1]
            _pack_compiled(G, data, sample_major)
            return cls(data, n)
        data = np.empty((m, nb), dtype=np.uint8)
        step = max(1, _CHUNK_CALLS // max(4 * nb, 1))
        for start in range(0, m, step):
            stop = min(start + step, m)
            codes = np.zeros((4 * nb, stop - start), dtype=np.uint8)
            codes[:n] = CALL_CODES[np.asarray(G[:, start:stop]) & 3]
            codes = codes.reshape(nb, 4, stop - start)
            data[start:stop] = (codes[:, 0] | (codes[:, 1] << 2) | (codes[:, 2] << 4)
                                | (codes[:, 3] << 6)).T
        return cls(data, n)

    @property
    def nbytes(self) -> int:
        return self.data.nbytes

    @property
    def size(self) -> int:
        return self.shape[0] * self.shape[1]

    def _decode_columns(self, idx: np.ndarray) -> np.ndarray:
        """int8 calls (n, k) of variants ``idx``, decoded in bounded chunks."""
        n = self.shape[0]
        out = np.empty((idx.size, n), dtype=np.int8)
        if HAS_NUMBA and idx.size and n:
            _decode_columns_compiled(self.data, idx, n, out)
            return out.T
        step = max(1, _CHUNK_CALLS // max(4 * self.data.shape[1], 1))
        for start in range(0, idx.size, step):
            rows = np.asarray(self.data[idx[start : start + step]])
            out[start : start + rows.shape[0]] = _BYTE_CALLS[rows].reshape(rows.shape[0], -1)[:, :n]
        return out.T

    def _qc_columns(self, idx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Called-sample count and summed dosage of variants ``idx``."""
        called = np.zeros(idx.size, dtype=np.int64)
        twice_ac = np.zeros(idx.size, dtype=np.int64)
        if HAS_NUMBA and idx.size and self.shape[0]:
            _qc_compiled(self.data, idx, self.shape[0], _QC_SEGMENT_BYTES, called, twice_ac)
        elif idx.size and self.shape[0]:
            last = self.data.shape[1] - 1
            valid = (self.shape[0] - 1) % 4 + 1
            total = _BYTE_QC[valid, self.data[idx, last]]
            called[:] = total & 0xFFFFFFFF
            twice_ac[:] = total >> 32
            step = min(_QC_SEGMENT_BYTES, max(1, _CHUNK_CALLS // (8 * idx.size)))
            for b in range(0, last, step):
                total = _BYTE_QC[4, self.data[idx, b:min(b + step, last)]].sum(axis=1)
                called += total & 0xFFFFFFFF
                twice_ac += total >> 32
        return called, twice_ac

    def __getitem__(self, key):
        """Select samples and variants independently (Cartesian indexing)."""
        rows, cols = key if isinstance(key, tuple) else (key, slice(None))
        scalar = isinstance(cols, (int, np.integer))
        idx = _column_indices([cols] if scalar else cols, self.shape[1])
        n = self.shape[0]
        if isinstance(rows, slice) and rows.indices(n) == (0, n, 1):
            calls = self._decode_columns(idx)
            return calls[:, 0] if scalar else calls
        if not scalar and isinstance(rows, (list, np.ndarray)):
            mask = np.asarray(rows)
            if mask.dtype == bool and mask.ndim == 2:  # cell mask, not a sample selection
                return self._decode_columns(idx)[mask]
        selected = _sample_indices(rows, n)
        samples = selected.reshape(-1)
        out = np.empty((samples.size, idx.size), dtype=np.int8)
        # Bound both axes of the broadcast gather, including tall subsets.
        height = max(1, min(samples.size, _CHUNK_CALLS // 16))  # two int64 vectors
        width = max(1, _CHUNK_CALLS // height)
        for i in range(0, samples.size, height):
            take = samples[i:i + height, None]
            byte, slot = take >> 2, take & 3
            for j in range(0, idx.size, width):
                raw = self.data[idx[j:j + width], byte]
                out[i:i + height, j:j + width] = _BYTE_CALLS[raw, slot]
        if selected.ndim == 0:
            return out[0, 0] if scalar else out[0]
        return out[:, 0].reshape(selected.shape) if scalar else out.reshape(*selected.shape, idx.size)

    def __array__(self, dtype=None, copy=None):
        out = self._decode_columns(np.arange(self.shape[1]))
        return out if dtype is None else out.astype(dtype)

    def __len__(self) -> int:
        return self.shape[0]

    def take_variants(self, variant_indices, *, directory=None) -> "PackedCalls":
        """Select packed rows without decoding. Mapped inputs stay mapped.

        A contiguous selection of read-only mapped rows shares storage;
        other mapped selections are copied in bounded chunks to a temporary
        file. Writable inputs retain independent copies for index arrays.
        """
        idx = _column_indices(variant_indices, self.shape[1])
        if idx.ndim != 1:
            raise IndexError("variant selection must be one-dimensional")
        if isinstance(self.data, np.memmap) and idx.size and self.data.shape[1]:
            if (not self.data.flags.writeable and
                    (idx.size == 1 or np.all(np.diff(idx) == 1))):
                return PackedCalls(self.data[idx[0]:idx[-1] + 1], self.shape[0])
            return self._copy_variants_to_file(idx, directory=directory)
        key = variant_indices if isinstance(variant_indices, slice) else idx
        return PackedCalls(np.ascontiguousarray(self.data[key]), self.shape[0])

    def _copy_variants_to_file(self, idx, *, directory=None, missing=None):
        """Copy selected rows, optionally masking samples, with bounded RAM."""
        import tempfile

        from mixmogam._stream import Readahead

        nb = self.data.shape[1]
        step = max(1, _SPILL_BYTES // max(nb, 1))
        source = (Readahead.for_array(self.data, _SPILL_BYTES)
                  if idx.size < 2 or np.all(np.diff(idx) >= 0) else None)
        with tempfile.TemporaryFile(prefix="mixmogam-variants-", suffix=".bed", dir=directory) as fh:
            if source is not None:
                source.begin()
            for start in range(0, idx.size, step):
                take = idx[start:start + step]
                if source is not None:
                    source.at(take)
                data = np.asarray(self.data[take])
                if missing is not None:
                    PackedCalls(data, self.shape[0])._set_missing(missing)
                fh.write(data.data)
                del data
            fh.flush()
            mm = np.memmap(fh, dtype=np.uint8, mode="r", shape=(idx.size, nb))
            mm.filename = None  # fingerprint temporary panels by their contents
        return PackedCalls(mm, self.shape[0])

    def with_missing(self, samples) -> "PackedCalls":
        """A copy with every call of the masked samples set to a no-call."""
        if isinstance(self.data, np.memmap) and self.data.size:
            return self._copy_variants_to_file(np.arange(self.shape[1]), missing=samples)
        result = PackedCalls(self.data.copy(), self.shape[0])
        result._set_missing(samples)
        return result

    def _set_missing(self, samples):
        """Set missing calls in owned, writable packed data."""
        samples = np.flatnonzero(np.asarray(samples, dtype=bool))
        keep = np.full(self.data.shape[1], 0xFF, dtype=np.uint8)
        add = np.zeros(self.data.shape[1], dtype=np.uint8)
        shift = (2 * (samples & 3)).astype(np.uint8)
        np.bitwise_and.at(keep, samples >> 2, ~(np.uint8(3) << shift))
        np.bitwise_or.at(add, samples >> 2, np.uint8(1) << shift)
        np.bitwise_and(self.data, keep, out=self.data)
        np.bitwise_or(self.data, add, out=self.data)

    def take_samples(self, sample_indices, *, n_threads: int = 1,
                     directory=None, in_memory: bool = False, missing=None) -> "PackedCalls":
        """Packed calls of the selected samples, repacked in bounded chunks.

        A memory-mapped source (``numpy.memmap``, e.g. a bed file loaded
        with ``mmap=True``) gives a memory-mapped result: the repacked rows
        are written in bounded chunks to a temporary file in ``directory``
        (default: the system temp directory, ``TMPDIR``), which is mapped
        read-only and removed automatically when released. The write buffer
        stays about one chunk whatever the panel size (disk use: the new panel,
        ceil(k / 4) bytes per variant). Resident memory stays near one chunk
        where the kernel honors ``MADV_DONTNEED`` (Linux); on macOS the drop-behind is
        advisory and the scanned source's clean pages stay resident
        (reclaimable, no footprint growth). Other sources are repacked in
        memory. ``n_threads``
        Numba workers repack variants in parallel; values are the same.
        ``in_memory=True`` repacks a mapped source in memory too (a block of
        variants, say). Selecting every sample in its original order shares
        read-only mapped storage unless ``in_memory=True``. ``missing``, a
        boolean mask over the selected samples, makes their calls no-calls
        as they are repacked (:meth:`with_missing` without a second copy).
        """
        rows = _sample_indices(sample_indices, self.shape[0])
        n_new = rows.size
        nb = (n_new + 3) // 4
        if missing is not None:
            missing = np.asarray(missing, dtype=bool)
            if missing.shape != (n_new,):
                raise ValueError("missing must be one boolean per selected sample")
        if (not in_memory and isinstance(self.data, np.memmap) and not self.data.flags.writeable
                and n_new == self.shape[0] and np.array_equal(rows, np.arange(self.shape[0]))):
            if missing is None:
                return PackedCalls(self.data, self.shape[0])
            if self.data.size:  # every row in place: copy rows, not samples
                return self._copy_variants_to_file(np.arange(self.shape[1]), directory=directory, missing=missing)
        if (rows.ndim == 1 and isinstance(self.data, np.memmap)
                and not in_memory and self.shape[1] and nb):
            return self._take_samples_to_file(np.ascontiguousarray(rows), n_threads, directory, missing)
        data = np.empty((self.shape[1], nb), dtype=np.uint8)
        if HAS_NUMBA and rows.ndim == 1:
            self._repack(self.data, np.ascontiguousarray(rows), data, n_threads)
        else:
            step = max(1, _CHUNK_CALLS // max(4 * nb, 1))
            for start in range(0, self.shape[1], step):
                cols = np.arange(start, min(start + step, self.shape[1]))
                data[start : start + cols.size] = PackedCalls.pack(self[rows, cols]).data
        result = PackedCalls(data, n_new)
        if missing is not None:
            result._set_missing(missing)
        return result


    @staticmethod
    def _repack(data, rows, out, n_threads: int) -> None:
        if n_threads > 1 and out.shape[0] > 1:
            from mixmogam._vb import _numba_thread_limit, _validate_n_threads

            with _numba_thread_limit(min(_validate_n_threads(n_threads), out.shape[0])):
                _take_samples_parallel(data, rows, out)
        else:
            _take_samples_compiled(data, rows, out)

    def _take_samples_to_file(self, rows, n_threads: int, directory, missing=None) -> "PackedCalls":
        """:meth:`take_samples` of a mapped source through a temporary file."""
        import tempfile

        from mixmogam._stream import Readahead

        m, n_new = self.shape[1], rows.size
        nb = (n_new + 3) // 4
        per_row = max(self.data.shape[1], nb, 1) if HAS_NUMBA else max(8 * n_new, 1)
        step = max(1, _SPILL_BYTES // per_row)
        source = Readahead.for_array(self.data, _SPILL_BYTES)
        buffer = np.empty((min(step, m), nb), dtype=np.uint8)
        with tempfile.TemporaryFile(prefix="mixmogam-samples-", suffix=".bed", dir=directory) as fh:
            if source is not None:
                source.begin()
            for start in range(0, m, step):
                stop = min(start + step, m)
                if source is not None:
                    source.at(np.arange(start, stop))
                out = buffer[: stop - start]
                if HAS_NUMBA:
                    self._repack(self.data[start:stop], rows, out, n_threads)
                else:
                    calls = PackedCalls(self.data[start:stop], self.shape[0])
                    out[:] = PackedCalls.pack(calls[rows]).data
                if missing is not None:
                    PackedCalls(out, n_new)._set_missing(missing)
                fh.write(out.data)
            fh.flush()
            mm = np.memmap(fh, dtype=np.uint8, mode="r", shape=(m, nb))
            mm.filename = None
        return PackedCalls(mm, n_new)
