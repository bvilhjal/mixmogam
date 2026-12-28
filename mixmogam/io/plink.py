"""PLINK readers and writers: binary bed/bim/fam plus legacy tped/tfam."""

from __future__ import annotations

from contextlib import ExitStack
import os
from typing import Optional
import warnings

import numpy as np

from mixmogam._packed import _map_readonly
from mixmogam.genotypes import Genotypes, MISSING, PackedCalls
from . import _primary_file, _staged_file

__all__ = ["read_plink", "write_plink", "read_tped"]

_BED_MAGIC = b"\x6c\x1b\x01"
# Bound packed input retained alongside decoded calls. One complete variant
# is the minimum read; per-variant unpacking scratch is separate.
_BED_READ_BYTES = 8 * 1024**2


def _chromosomes(labels):
    """Keep chromosome identities, including non-autosomal labels."""
    labels = [str(c).removeprefix("chr").removeprefix("CHR") for c in labels]
    return np.array(labels, dtype=np.int64 if all(c.isdigit() for c in labels) else str)


def _read_fam(path: str):
    samples = []
    phenos = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split()
            if not parts:
                continue
            if len(parts) < 2:
                raise ValueError("fam row needs family and individual IDs")
            samples.append(parts[1])
            phenos.append(parts[5] if len(parts) > 5 else "NA")
    return np.array(samples), np.array(phenos)


def _read_bim(path: str):
    chrom, rs, pos, a1, a2 = [], [], [], [], []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split()
            if not parts:
                continue
            if len(parts) != 6:
                raise ValueError("bim row must contain six fields")
            chrom.append(parts[0])
            rs.append(parts[1])
            pos.append(int(parts[3]))
            a1.append(parts[4])
            a2.append(parts[5])
    return (_chromosomes(chrom), np.array(rs, dtype=object),
            np.array(pos, dtype=np.int64), np.array(a1), np.array(a2))


def read_plink(prefix: str, max_variants: Optional[int] = None, packed: bool = False,
               mmap: bool = False) -> Genotypes:
    """Read PLINK 1 binary files, counting BIM allele A1 (0/1/2).

    By default the calls are decoded to int8 (one byte per call).
    ``packed=True`` keeps the bed's two-bit codes in memory, a quarter of
    the bytes, and ``mmap=True`` maps them from the file read-only, so the
    genotypes occupy only the page cache; both are
    :class:`~mixmogam._packed.PackedCalls` and give the same results.

    Individual IDs must be unique across families; duplicate IIDs are
    rejected rather than silently conflated during phenotype alignment.
    """
    prefix, bed = _primary_file(prefix, ".bed")
    samples, _ = _read_fam(f"{prefix}.fam")
    chrom, rs, pos, a1, a2 = _read_bim(f"{prefix}.bim")
    n = samples.size
    m = rs.size
    if max_variants is not None:
        if not isinstance(max_variants, (int, np.integer)) or max_variants < 0:
            raise ValueError("max_variants must be a non-negative integer")
        m = min(m, max_variants)
    meta = dict(sample_ids=samples, chromosome=chrom[:m], position=pos[:m],
                variant_ids=rs[:m], allele1=a1[:m], allele2=a2[:m])
    nbytes_row = (n + 3) // 4
    with open(bed, "rb") as fh:
        magic = fh.read(3)
        if magic != _BED_MAGIC:
            raise ValueError(f"{bed} is not a SNP-major PLINK bed file")
        stat = os.fstat(fh.fileno())
        expected = 3 + nbytes_row * rs.size  # validate all BIM rows before any prefix read
        if stat.st_size != expected:
            problem = "truncated" if stat.st_size < expected else "has surplus data"
            raise ValueError(f"bed file {problem}: expected {expected} bytes from BIM/FAM, "
                             f"found {stat.st_size}")
        if packed or mmap:
            if mmap and m * nbytes_row:
                data = _map_readonly(fh, 3, (m, nbytes_row), stat=stat)
            else:
                data = np.fromfile(fh, dtype=np.uint8, count=m * nbytes_row).reshape(m, nbytes_row)
            return Genotypes(PackedCalls(data, n), **meta)
        # BED is variant-major. Keep each decoded variant contiguous, both
        # for these writes and for the subsequent blocked standardization.
        # The public array remains samples by variants, with identical calls.
        G = np.empty((n, m), dtype=np.int8, order="F")
        rows = max(1, _BED_READ_BYTES // max(nbytes_row, 1))
        for start in range(0, m, rows):
            count = min(rows, m - start)
            raw = np.frombuffer(fh.read(nbytes_row * count), dtype=np.uint8)
            if raw.size < nbytes_row * count:
                raise ValueError("bed file truncated")
            raw = raw.reshape(count, nbytes_row)
            # Decode the whole block through the same packed-call kernel as
            # QC and the scanners, not one Python unpack per variant.
            idx = np.arange(count, dtype=np.int64)
            G[:, start:start + count] = PackedCalls(raw, n)._decode_columns(idx)
            del raw
    return Genotypes(G, **meta)


def write_plink(gt: Genotypes, prefix: str) -> None:
    """Write SNP-major bed, counting ``gt.allele1``.

    Containers without allele metadata use synthetic A/G labels. Supply
    both allele arrays when exporting real association data.
    """
    n, m = gt.n_samples, gt.n_variants
    ids = gt.sample_ids.astype(str)
    if any(not s or any(c.isspace() for c in s) for s in ids):
        raise ValueError("PLINK individual IDs must be non-empty and contain no whitespace")
    paths = [f"{prefix}.{suffix}" for suffix in ("fam", "bim", "bed")]
    nbytes_row = (n + 3) // 4
    rows = max(1, _BED_READ_BYTES // max(nbytes_row, 1))
    with ExitStack() as stack:
        fam, bim, bed = (stack.enter_context(_staged_file(path)) for path in paths)
        with open(fam, "w", encoding="utf-8") as fh:
            for s in ids:
                fh.write(f"0 {s} 0 0 0 -9\n")
        with open(bim, "w", encoding="utf-8") as fh:
            a1 = np.full(m, "A") if gt.allele1 is None else gt.allele1
            a2 = np.full(m, "G") if gt.allele2 is None else gt.allele2
            for c, p, v, first, second in zip(gt.chromosome, gt.position, gt.variant_ids, a1, a2):
                fh.write(f"{c} {v} 0 {p} {first} {second}\n")
        with open(bed, "wb") as fh:
            fh.write(_BED_MAGIC)
            for start in range(0, m, rows):
                stop = min(start + rows, m)
                data = gt.G.data[start:stop] if gt.packed else PackedCalls.pack(gt.G[:, start:stop]).data
                fh.write(data.tobytes())
        backups = []
        replaced = []
        try:
            for path in paths:
                if os.path.lexists(path):
                    backup = f"{path}.bak.{os.getpid()}"
                    i = 0
                    while os.path.lexists(backup):
                        i += 1
                        backup = f"{path}.bak.{os.getpid()}.{i}"
                    try:
                        os.link(path, backup)
                    except OSError:
                        import shutil
                        shutil.copy2(path, backup)
                    backups.append((path, backup))
            for staged, path in zip((fam, bim, bed), paths):
                os.replace(staged, path)
                replaced.append(path)
        except BaseException:
            backup_map = dict(backups)
            for path in reversed(replaced):
                if path in backup_map:
                    try:
                        os.replace(backup_map.pop(path), path)
                    except OSError:
                        pass
                else:
                    try:
                        os.unlink(path)
                    except OSError:
                        pass
            for _, backup in backups:
                if os.path.lexists(backup):
                    try:
                        os.unlink(backup)
                    except OSError:
                        pass
            raise
        for _, backup in backups:
            try:
                os.unlink(backup)
            except OSError:
                pass


def read_tped(prefix: str) -> Genotypes:
    """Read biallelic TPED allele pairs; count the first sorted allele.

    The old mixmogam one-dosage-per-sample layout is also read, with a
    warning; it is not the PLINK TPED format.
    """
    prefix, tped = _primary_file(prefix, ".tped")
    samples, _ = _read_fam(f"{prefix}.tfam")
    n = samples.size
    chrom_l, rs_l, pos_l, rows, a1, a2 = [], [], [], [], [], []
    legacy = False
    with open(tped, encoding="utf-8") as fh:
        for line in fh:
            parts = line.split()
            if not parts:
                continue
            chrom_l.append(parts[0])
            rs_l.append(parts[1])
            pos_l.append(int(parts[3]))
            if len(parts) == 4 + 2 * n:
                calls = np.array(parts[4:]).reshape(n, 2)
                alleles = np.unique(calls[calls != "0"])
                if alleles.size > 2:
                    raise ValueError("TPED contains more than two alleles")
                first = alleles[0] if alleles.size else "0"
                second = alleles[1] if alleles.size > 1 else "0"
                g = (calls == first).sum(axis=1)
                g[np.any(calls == "0", axis=1)] = MISSING
                a1.append(first)
                a2.append(second)
            elif len(parts) == 4 + n:
                legacy = True
                g = np.array(parts[4:], dtype=np.float64)
                g[g == 9] = MISSING
                a1.append("0")
                a2.append("0")
            else:
                raise ValueError("TPED row needs two alleles per TFAM sample")
            rows.append(g)
    if legacy:
        warnings.warn("reading legacy mixmogam dosage rows, not PLINK TPED allele pairs", stacklevel=2)
    G = np.asarray(rows).reshape(len(rows), n).T
    return Genotypes(
        G,
        sample_ids=samples,
        chromosome=_chromosomes(chrom_l),
        position=np.array(pos_l, dtype=np.int64),
        variant_ids=np.array(rs_l, dtype=object),
        allele1=np.array(a1), allele2=np.array(a2),
    )
