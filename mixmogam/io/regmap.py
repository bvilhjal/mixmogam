"""RegMap/v1 custom CSV genotype formats (A. thaliana 250K/1001-style).

The v1 ``parse_snp_data`` formats: per-chromosome CSV files whose first two
columns are Chromosome and Position, followed by one genotype column per
accession. ``data_format`` selects the cell coding:

- ``nucleotides``: IUPAC bases / pairs (converted to binary relative to a
  reference accession)
- ``binary``: 0/1 haploid calls
- ``int``/``diploid_int``: 0/1/2 dosages
- ``float``: integral numeric hard calls (fractional dosages are unsupported)
"""

from __future__ import annotations

from os import PathLike
from typing import Optional, Sequence

import numpy as np

from mixmogam.genotypes import Genotypes, MISSING

__all__ = ["read_regmap"]

# Rows decoded together. The full 250K panel (214,051 rows x 1,307
# accessions) once peaked at a 21 GB footprint when every line, cell
# reference and float64 value was held at once; per chunk it is ~50 MB.
_ROWS_PER_CHUNK = 4096
_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
          "S": "CG", "W": "AT", "K": "GT", "M": "AC"}
_NA_BASES = {"", ".", "-", "NA", "N", "B", "D", "H", "V"}


def read_regmap(
    paths: Sequence[str | PathLike[str]],
    data_format: str = "diploid_int",
    sample_ids: Optional[Sequence[str]] = None,
    reference: Optional[str] = None,
    stride: int = 1,
    max_variants: Optional[int] = None,
    rust: bool = False,
) -> Genotypes:
    """Merge per-chromosome genotype files into one Genotypes container.

    Files are UTF-8 (an optional BOM is accepted) and comma- or
    whitespace-delimited.

    ``reference`` (an accession column name) is required for the
    ``nucleotides`` format; genotypes are coded as the number of alleles
    differing from the reference accession's allele (0/1/2), matching v1's
    ``getSnpsData`` binary-relative-to-reference convention for haploids.
    The reference must have one known allele per row. IUPAC letters that
    specify two bases are heterozygotes; less specific or partial calls are
    missing.

    ``stride`` keeps every s-th variant and ``max_variants`` caps the total.
    Lines stream through in chunks, so memory follows the kept int8 calls,
    not the file size.

    ``rust=True`` parses the numeric formats in the optional Rust backend
    (:mod:`mixmogam._rust`), with the same calls, validation and options;
    the header is still read here.
    """
    if data_format not in ("nucleotides", "binary", "int", "diploid_int", "float"):
        raise ValueError(f"unknown data_format {data_format!r}")
    if not isinstance(rust, (bool, np.bool_)):
        raise TypeError("rust must be True or False")
    native = None
    if rust:
        if data_format == "nucleotides":
            raise ValueError("rust=True reads the numeric formats; use rust=False for nucleotides")
        if not isinstance(stride, (int, np.integer)) or isinstance(stride, bool) or stride < 1:
            raise ValueError("stride must be a positive integer")
        from mixmogam._rust import require
        native = require()
    chroms, poss, ids, blocks = [], [], [], []
    for path in paths:
        budget = None if max_variants is None else max_variants - sum(b.shape[0] for b in blocks)
        if budget is not None and budget <= 0:
            continue
        with open(path, encoding="utf-8-sig") as fh:
            first_line = fh.readline().rstrip("\n")
            heading, comma, _ = first_line.partition(",")
            delim = "," if comma and len(heading.split()) == 1 else None
            first = first_line.split(delim)
            if len(first) < 2 or not first[0].strip().lower().startswith("chrom"):
                raise ValueError(f"{path}: missing header row (first cell 'Chromosome')")
            header = [h.strip() for h in first[2:]]
            column = {name: j for j, name in enumerate(header)}
            if len(column) != len(header):
                raise ValueError(f"{path}: duplicate sample IDs")
            cols = (list(sample_ids) if sample_ids is not None else header) if not ids else ids
            parse_cols = cols
            if data_format == "nucleotides":
                if reference is None or reference not in column:
                    raise ValueError("nucleotides format requires a reference accession column")
                if reference not in cols:
                    parse_cols = [*cols, reference]
            absent = set(parse_cols) - column.keys()
            if absent:
                raise ValueError(f"{path}: requested samples absent: {sorted(absent)[:5]}")
            col_idx = [column[c] for c in parse_cols]
            if native is not None:
                ch_a, pos_a, calls = native.read_regmap_numeric(
                    path, delim == ",", col_idx, int(stride), None if budget is None else int(budget))
                if data_format == "binary" and calls.size and calls.max() > 1:
                    raise ValueError("binary format requires hard calls 0/1 and -1 for missing")
                chroms.append(ch_a)
                poss.append(pos_a)
                blocks.append(calls)
                ids = cols
                continue
            ch, pos, rows, parts_G = [], [], [], []
            kept = 0
            for i, line in enumerate(fh):
                if i % stride:
                    continue
                if budget is not None and kept == budget:
                    break
                # RegMap files pad cells (", "); a padded " NA" is still missing.
                parts = line.rstrip("\n").replace(" ", "").split(delim) if delim else line.split()
                if len(parts) != len(first):
                    raise ValueError(f"{path}: row {i + 2} has {len(parts)} fields, expected {len(first)}")
                chrom = int(parts[0])
                if not -(2**31) <= chrom < 2**31:
                    raise OverflowError("chromosome is outside the int32 range")
                ch.append(chrom)
                pos.append(int(parts[1]))
                rows.append([parts[2 + k] for k in col_idx])
                kept += 1
                if len(rows) == _ROWS_PER_CHUNK:
                    parts_G.append(_decode_rows(rows, data_format, reference, parse_cols)[:, :len(cols)])
                    rows = []
            if rows or not parts_G:
                parts_G.append(_decode_rows(rows, data_format, reference, parse_cols)[:, :len(cols)])
        chroms.append(np.array(ch, dtype=np.int32))
        poss.append(np.array(pos, dtype=np.int64))
        blocks.append(np.vstack(parts_G))
        ids = cols
    if not blocks:
        raise ValueError("no genotype variants were read")
    G = np.vstack(blocks)  # (m, n) SNP-major -> transpose below
    all_ch = np.concatenate(chroms)
    all_pos = np.concatenate(poss)
    return Genotypes(
        G.T,
        sample_ids=ids,
        chromosome=all_ch,
        position=all_pos,
        variant_ids=np.array(
            [f"{c}:{p}" for c, p in zip(all_ch, all_pos)], dtype=object
        ),
    )


def _decode_rows(rows, data_format, reference, cols) -> np.ndarray:
    """One chunk of cell strings as int8 calls (variants x samples)."""
    arr = np.empty((len(rows), len(cols)), dtype=object)
    for i, row in enumerate(rows):
        arr[i] = row
    if data_format == "nucleotides":
        return _decode_nucleotides(arr, reference, cols)
    G = _decode_numeric(arr)
    # Validate here, as the container would: int8 narrowing otherwise
    # truncates fractional dosages and wraps large values into valid calls.
    if G.size and (G.min() < -1 or G.max() > (1 if data_format == "binary" else 2)
                   or np.any(G != np.floor(G))):
        codes = "0/1" if data_format == "binary" else "0/1/2"
        raise ValueError(f"{data_format} format requires hard calls {codes} and -1 for missing")
    return G.astype(np.int8)


def _decode_numeric(arr: np.ndarray) -> np.ndarray:
    """Vectorized decode of numeric cells (NA/blank -> MISSING)."""
    m, n = arr.shape
    flat = np.array([v if v not in ("NA", "N", "-", "") else "nan" for row in arr for v in row], dtype=np.float64)
    flat[np.isnan(flat)] = MISSING
    return flat.reshape(m, n)


def _nucleotide_alleles(cell):
    cell = cell.strip().upper()
    if "/" in cell:
        pair = cell.split("/")
        if len(pair) == 2:
            if any(base in _NA_BASES for base in pair):
                return ""
            if all(base in ("A", "C", "G", "T") for base in pair):
                return "".join(pair)
    elif cell in _IUPAC:
        return _IUPAC[cell]
    elif cell in _NA_BASES:
        return ""
    raise ValueError(f"invalid RegMap nucleotide call {cell!r}")


def _decode_nucleotides(arr: np.ndarray, reference, cols) -> np.ndarray:
    m, n = arr.shape
    # IUPAC -> dosage relative to reference accession.
    # Single letters are haploid calls (0/1 dosage); explicit "X/Y" pairs
    # are diploid (0/1/2), matching the v1 RegMap convention.
    ref_idx = cols.index(reference)
    out = np.empty((m, n), dtype=np.int8)
    for i in range(m):
        ref_alleles = _nucleotide_alleles(arr[i, ref_idx])
        if not ref_alleles or ref_alleles[0] != ref_alleles[-1]:
            raise ValueError("RegMap reference call must specify a single known allele")
        base = ref_alleles[0]
        for j in range(n):
            alleles = _nucleotide_alleles(arr[i, j])
            out[i, j] = len(alleles) - alleles.count(base) if alleles else MISSING
    return out


