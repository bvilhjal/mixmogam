"""Build the phased EUR window reference from the public 1000 Genomes Phase 3 VCFs."""
from pathlib import Path
import argparse
import gzip

import numpy as np

PANEL = "integrated_call_samples_v3.20130502.ALL.panel"
VCF = "ALL.chr{}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"


def windows(path, eur, start):
    """Select 64 common biallelic SNPs spaced by rank per 384 kb window."""
    data = {}
    with gzip.open(path, "rb") as f:
        for line in f:
            if line.startswith(b"##"):
                continue
            if line.startswith(b"#CHROM"):
                samples = line.split()[9:]
                idx = np.array([i for i, s in enumerate(samples) if s in eur])
                if len(idx) != len(eur):
                    raise ValueError("VCF and panel samples disagree")
                continue
            _, bp, _, ref, alt, _, status, info, fmt, calls = line.split(b"\t", 9)
            block, offset = divmod(int(bp) - start - 1, 500_000)
            if (block < 0 or offset >= 384_000 or status != b"PASS" or fmt != b"GT"
                    or len(ref) != 1 or len(alt) != 1 or b"VT=SNP" not in info):
                continue
            if not 0.049 <= float(info.split(b"EUR_AF=")[1].split(b";")[0]) <= 0.951:
                continue
            selected = np.frombuffer(calls, dtype="u1").reshape(len(samples), 4)[idx]
            alleles = selected[:, ::2].ravel() - ord("0")
            if np.any(selected[:, 1] != ord("|")) or alleles.max() > 1:
                raise ValueError("expected complete phased biallelic calls")
            if 0.05 <= alleles.mean() <= 0.95:
                data.setdefault(block, {})[offset + 1] = alleles
    good = sorted(k for k in data if len(data[k]) >= 64)
    if len(good) < 48:
        raise ValueError(f"only {len(good)} usable windows")
    for slot in np.linspace(0, len(good)-1, 48).round().astype(int):
        block = good[slot]
        sites = data[block]
        pos = np.array(sorted(sites))[np.linspace(0, len(sites)-1, 64).round().astype(int)]
        yield start + block * 500_000, pos, np.stack([sites[j] for j in pos], axis=1)


def reference(root, out):
    with (root / PANEL).open("rb") as f:
        eur = {s[0] for s in map(bytes.split, f) if s[2] == b"EUR"}
    if len(eur) != 503:
        raise ValueError("expected Phase 3 EUR panel")
    rows = [(c, *row) for c, start in [(21, 14_000_000), (22, 16_000_000)]
            for row in windows(root / VCF.format(c), eur, start)]
    c, start, positions, h = map(np.array, zip(*rows))
    np.savez(out, chromosome=c, start=start, positions=positions, h=h)
    print("Phased reference (windows, haplotypes, markers)", h.shape)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    reference(args.root, args.out)
