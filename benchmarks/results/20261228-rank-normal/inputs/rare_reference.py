"""Reselect SNPs inside the 96 original MixMoGAM windows without reading outcomes.

Run with Python, one argument each for the original retrospective directory
(with eur.npz and ref/), original other.npy and a fresh destination directory.
Single-pass gzip. Work on one window at a time, retaining both source orders.
"""
from pathlib import Path
import gzip
import hashlib
import sys
import time
import numpy as np

PANEL = "integrated_call_samples_v3.20130502.ALL.panel"
VCF = "ALL.chr{}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
BANDS = [(0., .001), (.001, .005), (.005, .01), (.05, .5)]


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def band(p):
    return np.select([(p>0) & (p<=.001), (p>.001) & (p<=.005),
                      (p>.005) & (p<=.01), (p>=.05) & (p<=.5)],
                     [0,1,2,3], default=4)


def choose(sites, window):
    pos = np.array(sorted(sites), dtype=np.int64)
    x = np.stack([sites[j] for j in pos])
    p = (x[:, :1006].mean(1)+x[:, 1006:].mean(1))/2
    flip = p > .5
    x[flip] = 1 - x[flip]
    # Recompute after flipping, to keep symmetric boundary decisions.
    p = (x[:, :1006].mean(1)+x[:, 1006:].mean(1))/2
    groups = band(p)
    used = p == 0
    chosen = []
    short = []
    for g in range(4):
        # Split each frequency stratum into 16 equal genomic intervals.
        # Take sites closest to their midpoint, skipping already taken sites.
        idx = np.flatnonzero(groups == g)
        for t in (np.arange(16)+.5)*24000:
            free = idx[~used[idx]]
            if len(free):
                j = free[np.argmin(abs(pos[free]-t))]
                used[j] = True
                chosen.append(j)
            else:
                short.append((g, t))
    if short:
        print("shortfall window", window, "available by band", np.bincount(groups, minlength=5)[:4],
              "fill slots by nearest available frequency within window", len(short))
    for g, t in short:
        low, high = BANDS[g]
        free = np.flatnonzero(~used)
        dev = np.maximum(low-p[free], p[free]-high)
        j = free[np.lexsort((abs(pos[free]-t), dev))[0]]
        used[j] = True
        chosen.append(j)
    ix = np.sort(chosen)
    assert len(ix) == 64 and np.all(np.diff(pos[ix]) > 0) and (p[ix] > 0).all()
    return pos[ix], x[ix, :1006].T, x[ix, 1006:].T, len(short), int(flip[ix].sum())


def build(original, previous, dest):
    start_time = time.monotonic()
    dest.mkdir(parents=True, exist_ok=True)
    if any((dest / k).exists() for k in ("ref.npz", "other.npy")):
        raise FileExistsError("choose a new destination")
    root = original / "ref"
    with (root / PANEL).open("rb") as f:
        next(f)
        panel = {s[0]: s[1:3] for s in map(bytes.split, f)}
    assert len(panel) == 2504
    with np.load(original/"eur.npz") as old:
        chrom, starts, old_pos, old_h = [old[k] for k in ("chromosome","start","positions","h")]
    old_b = np.load(previous)
    h, b = np.empty_like(old_h), np.empty_like(old_b)
    positions = np.zeros_like(old_pos)
    print("script", sha(__file__))
    print("bands", BANDS, "lower endpoints open except last, all upper endpoints closed")
    for path in (root/PANEL,original/"eur.npz",previous):
        print(path.name, sha(path))
    order = None
    shortfall = flips = 0
    for c in (21,22):
        path = root / VCF.format(c)
        windows = {int(starts[i]):i for i in np.flatnonzero(chrom == c)}
        check = {(int(starts[i])+int(offset)):(i,j) for i in windows.values()
                 for j,offset in enumerate(old_pos[i])}
        assert len(windows) == 48 and len(check) == 3072
        w = None
        sites = {}
        matched = 0
        with gzip.open(path, 'rb') as f:
            for line in f:
                if line.startswith(b'#CHROM'):
                    samples = line.split()[9:]
                    break
            assert len(samples)==len(panel) and set(samples)==panel.keys()
            a_idx = [i for i,s in enumerate(samples) if panel[s][1]==b'EUR']
            b_idx = [i for i,s in enumerate(samples) if panel[s][0] in (b'YRI',b'ESN')]
            assert (len(a_idx),len(b_idx))==(503,207)
            who = [samples[k] for k in a_idx+b_idx]
            assert order is None or who == order
            order = who
            print("chromosome", c, "ordered sample digest",hashlib.sha256(b'\n'.join(order)).hexdigest())
            take = np.array(a_idx + b_idx, np.intp)*4
            alleles = np.stack([take, take+2],axis=1).ravel()
            prev = 0
            for line in f:
                contig, coord, _ = line.split(b'\t',2)
                bp = int(coord)
                assert bp >= prev and int(contig) == c
                prev = bp
                offset = (bp-1)%500000 + 1
                wi = windows.get(bp-offset)
                if wi is None or offset>384000:
                    continue
                if wi != w:
                    if w is not None:
                        positions[w],h[w],b[w],s,n = choose(sites, w)
                        shortfall += s
                        flips += n
                    w, sites = wi, {}
                _,_,_,ref,alt,_,status,info,fmt,gts = line.split(b'\t',9)
                if (status!=b'PASS' or fmt!=b'GT' or ref not in (b'A',b'C',b'G',b'T')
                    or alt not in (b'A',b'C',b'G',b'T') or b'VT=SNP' not in info):
                    continue
                g = np.frombuffer(gts, dtype=np.uint8)
                if g.size != len(samples)*4:
                    continue
                x = g[alleles] - 48
                if x.max() > 1 or not np.all(g[take+1] == 124):
                    continue
                if bp in check:
                    i,j = check[bp]
                    if np.array_equal(old_h[i,:,j], x[:1006]) and np.array_equal(old_b[i,:,j],x[1006:]):
                        matched += 1
                        del check[bp]
                # Retain only the first eligible biallelic SNP at repeated positions.
                sites.setdefault(offset, x)
        positions[w],h[w],b[w],s,n = choose(sites, w)
        shortfall += s
        flips += n
        assert not check and matched==3072, list(check)[:5]
        print("chromosome",c,"all old EUR and YRI/ESN calls matched at",matched,
              "sites, elapsed", round(time.monotonic()-start_time,1))
    assert np.all((positions > 0)&(positions <= 384000)) and np.all(np.diff(positions,axis=1)>0)
    assert h.shape==(96,1006,64) and b.shape==(96,414,64) and h.dtype==b.dtype==np.uint8
    assert (h.max(), b.max()) == (1,1)
    a_freq,b_freq = h.mean(axis=1), b.mean(axis=1)
    p = (a_freq+b_freq)/2
    assert np.all((p>0)&(p<=.5))
    print("flipped", flips, "slots filled outside target band", shortfall)
    for k in range(5):
        mask = band(p)==k
        if not mask.any():
            continue
        print("band", k, "n",int(mask.sum()),"per window",mask.sum(axis=1).min(),mask.sum(axis=1).max(),
              "min/max MAF",p[mask].min(),p[mask].max(),
              "minor allele private to A/B", int((b_freq[mask]==0).sum()),int((a_freq[mask]==0).sum()))
    np.savez(dest/"ref.npz", h=h,positions=positions,start=starts,chromosome=chrom)
    np.save(dest/"other.npy", b)
    for path in (dest/"ref.npz",dest/"other.npy",root/VCF.format(21),root/VCF.format(22)):
        print(path.name,sha(path))
    print("elapsed", round(time.monotonic()-start_time, 1))


if __name__=="__main__":
    build(*map(Path,sys.argv[1:]))
