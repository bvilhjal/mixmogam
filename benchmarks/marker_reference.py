"""Extract phased YRI/ESN haplotypes at the frozen European panel's sites.

From the checkout, with REF pointing to a local 1000 Genomes Phase 3
directory containing the sample panel and chromosome 21 and 22 VCFs,
and OUT to a separate existing directory, run

    python -m benchmarks.retrospective_reference "$REF" "$OUT/eur.npz"
    python -m benchmarks.marker_reference "$REF" "$OUT/eur.npz" "$OUT/other.npy"

The second command checks the EUR allele calls at each position before
taking the corresponding YRI/ESN strands in VCF sample order. The European
MAF filter is unchanged. No further frequency filter is applied.
"""
from pathlib import Path
import argparse
import gzip

import numpy as np

if __package__:
    from .retrospective_reference import PANEL, VCF
else:
    from retrospective_reference import PANEL, VCF


def _extract(path, chrom, panel, selected, h, out):
    """Match coordinates and all 1,006 EUR alleles, including at repeated positions."""
    with gzip.open(path, "rb") as f:
        for line in f:
            if line.startswith(b"#CHROM"):
                samples = line.split()[9:]
                break
        else:
            raise ValueError(f"{path} lacks a VCF header")
        if len(samples) != len(panel) or set(samples) != panel.keys():
            raise ValueError("VCF and panel samples disagree")
        eur = [i for i, s in enumerate(samples) if panel[s][1] == b"EUR"]
        other = [i for i, s in enumerate(samples) if panel[s][0] in (b"YRI", b"ESN")]
        if len(eur) != 503 or len(other) != 207:
            raise ValueError("expected 503 EUR and 207 YRI/ESN samples")
        for line in f:
            c, bp, _ = line.split(b"\t", 2)
            bp = int(bp)
            if bp not in selected or int(c) != chrom:
                continue
            _, _, _, ref, alt, _, status, info, fmt, calls = line.split(b"\t", 9)
            if (status != b"PASS" or fmt != b"GT" or len(ref) != 1
                    or len(alt) != 1 or b"VT=SNP" not in info):
                continue
            w, j = selected[bp]
            g = np.frombuffer(calls, dtype="u1").reshape(len(samples), 4)
            if not np.array_equal(g[eur, ::2].ravel() - ord("0"), h[w, :, j]):
                continue
            alleles = g[other, ::2].ravel() - ord("0")
            if np.any(g[eur + other, 1] != ord("|")) or alleles.max() > 1:
                raise ValueError(f"expected phased binary alleles at {chrom}:{bp}")
            out[w, :, j] = alleles
            del selected[bp]
            if not selected:
                return
    raise ValueError(f"{len(selected)} sites unmatched on chromosome {chrom}")


def reference(root, eur, out):
    with (root / PANEL).open("rb") as f:
        next(f)
        panel = {s[0]: s[1:3] for s in map(bytes.split, f)}
    if len(panel) != 2504:
        raise ValueError("expected Phase 3 sample panel")
    with np.load(eur) as data:
        h, chrom = data["h"], data["chromosome"]
        positions = data["start"][:, None] + data["positions"]
    if h.shape != (96, 1006, 64) or chrom.shape != (96,) or positions.shape != (96, 64):
        raise ValueError("expected Phase 3 EUR reference with 96 windows of 64 sites")
    other = np.empty((96, 414, 64), np.uint8)
    for c in (21, 22):
        selected = {bp: (w, j) for w in np.flatnonzero(chrom == c)
                    for j, bp in enumerate(positions[w])}
        if len(selected) != 48 * 64:
            raise ValueError(f"expected 3072 unique positions on chromosome {c}")
        _extract(root / VCF.format(c), c, panel, selected, h, other)
    np.save(out, other)
    print("Phased YRI/ESN reference (windows, haplotypes, markers)", other.shape)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root", type=Path)
    parser.add_argument("eur", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    reference(args.root, args.eur, args.out)
