import hashlib
import json
import os
from contextlib import contextmanager

import numpy as np
import pytest

from mixmogam import Genotypes, _ld8, _stream
from mixmogam.cli import main
from mixmogam.io import iter_genotypes
from mixmogam.io.plink import read_plink, write_plink
from mixmogam.steps import hratt_step1


def _damage_bed(prefix, damage):
    if damage == "fam":
        fam = prefix.with_suffix(".fam")
        fam.write_text("".join(fam.read_text().splitlines(keepends=True)[:-1]))
    else:
        bed = prefix.with_suffix(".bed")
        original = bed.read_bytes()
        bed.write_bytes(original[:-1] if damage == "short" else original + b"\x00")


@pytest.mark.parametrize("reader", [{}, {"packed": True}, {"mmap": True}], ids=["dense", "packed", "mapped"])
@pytest.mark.parametrize("limit", [None, 0, 3])
@pytest.mark.parametrize("damage", ["fam", "short", "surplus"])
def test_bed_size_is_checked_before_variant_limit(tmp_path, reader, limit, damage):
    calls = np.arange(63, dtype=np.int8).reshape(9, 7) % 4 - 1
    prefix = tmp_path / "panel"
    write_plink(Genotypes(calls), prefix)
    np.testing.assert_array_equal(np.asarray(read_plink(prefix, max_variants=limit, **reader).G),
                                  calls[:, :limit])
    _damage_bed(prefix, damage)
    with pytest.raises(ValueError, match="bed file (truncated|has surplus data)"):
        read_plink(prefix, max_variants=limit, **reader)


@pytest.mark.parametrize("damage", ["fam", "short", "surplus"])
def test_streamed_bed_checks_full_size_before_first_block(tmp_path, damage):
    prefix = tmp_path / "panel"
    write_plink(Genotypes(np.zeros((9, 7), np.int8)), prefix)
    _damage_bed(prefix, damage)
    with pytest.raises(ValueError, match="bed file (truncated|has surplus data)"):
        next(iter_genotypes(prefix, chunk_bytes=9))


def test_step2_rejects_output_hardlinked_to_vcf(tmp_path, capsys):
    rng = np.random.default_rng(1391)
    gt = Genotypes(rng.binomial(2, 0.3, (60, 30)).astype(np.int8),
                   chromosome=np.repeat([1, 2, 3], 10))
    fit = tmp_path / "fit.npz"
    hratt_step1(rng.normal(size=gt.n_samples), gt, heritability_method="he").save(fit)
    vcf = tmp_path / "calls.vcf"
    with vcf.open("w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                 + "\t".join(gt.sample_ids) + "\n")
        codes = np.array(["0/0", "0/1", "1/1"])
        fh.write("1\t1\tv1\tG\tA\t.\tPASS\t.\tGT\t" + "\t".join(codes[gt.G[:, 0]]) + "\n")
    digest = hashlib.sha256(vcf.read_bytes()).digest()
    out = tmp_path / "out.tsv"
    os.link(vcf, out)
    status = main(["step2", "--step1", str(fit), "--geno", str(vcf), "--out", str(out)])
    assert hashlib.sha256(vcf.read_bytes()).digest() == digest
    assert status == 2
    assert "out paths must be distinct" in capsys.readouterr().err


@pytest.mark.parametrize("file_name,sidecars,target,extra", [
    ("bed", (".bed", ".bim", ".fam"), ".bed", []),
    ("bed.bed", (".bed", ".bim", ".fam"), ".bim", []),
    ("bed", (".bed", ".bim", ".fam"), ".fam", []),
    ("plink2.pgen", (".pgen", ".pvar.zst", ".psam"), ".pvar.zst", []),
    ("plink2", (".pgen", ".pvar.gz", ".psam"), ".psam", []),
    ("plink2.pgen.pgen", (".pgen", ".pvar", ".psam"), ".pvar", []),
    ("legacy.tped", (".tped", ".tfam"), ".tfam", []),
    ("eigen", (".geno", ".snp", ".ind"), ".snp", []),
    ("eigen.geno", (".geno", ".snp", ".ind"), ".ind", []),
    ("binary.bcf", (".bcf", ".bcf.csi"), ".bcf.csi", []),
    ("binary.bgen", (".bgen", ".sample"), ".sample", ["--dosage"]),
    ("binary.bgen", (".bgen", ".sample"), ".sample", ["--hard-call-threshold", "0.9"]),
])
def test_step2_checks_every_genotype_fileset_before_loading_fit(tmp_path, capsys, file_name, sidecars, target, extra):
    path = tmp_path / file_name
    for ending in sidecars:
        path.with_suffix(ending).write_bytes(b"input sentinel")
    if ".sample" in sidecars:
        extra = [*extra, "--sample", str(path.with_suffix(".sample"))]
    first = tmp_path / "first.vcf"
    first.touch()
    fit = tmp_path / "fit.npz"
    fit.write_bytes(b"invalid archive sentinel")  # check destinations before loading this
    dest = tmp_path / "results.tsv"
    dest.symlink_to(path.with_suffix(target))
    genos = [str(path)] if ".sample" in sidecars else [str(first), str(path)]
    status = main(["step2", "--step1", str(fit), "--geno", *genos, "--out", str(dest), *extra])
    assert status == 2
    assert "out paths must be distinct" in capsys.readouterr().err
    assert dest.read_bytes() == b"input sentinel"


@pytest.mark.parametrize("verify", [False, True])
@pytest.mark.skipif(os.name == "nt", reason="Windows disallows replacing an open mapped file")
def test_mapped_bed_replacement_cannot_seed_new_panels_cache(tmp_path, monkeypatch, verify):
    calls = np.random.default_rng(1391).integers(0, 3, (24, 10), dtype=np.int8)
    changed = calls.copy()
    changed[:, 1] = np.roll(calls[:, 1], 5)
    original, replacement = tmp_path / "panel", tmp_path / "other"
    write_plink(Genotypes(calls), original)
    write_plink(Genotypes(changed), replacement)
    old = read_plink(original, mmap=True)
    idx = np.array([0, 1, 3])
    mean, sd = calls[:, idx].mean(axis=0), calls[:, idx].std(axis=0)
    bed, other_bed = original.with_suffix(".bed"), replacement.with_suffix(".bed")

    def forbid_read(*args):
        pytest.fail("a trusted BED mapping needs no genotype pass to fingerprint it")

    with monkeypatch.context() as patch:
        patch.setattr(_stream, "_packed_rows", forbid_read)
        assert _stream.panel_fingerprint(old, idx)["kind"] == "bed-mmap"
    st = bed.stat()
    os.utime(other_bed, ns=(st.st_atime_ns, st.st_mtime_ns))
    os.replace(other_bed, bed)
    new = read_plink(original, mmap=True)
    options = {"cache_dir": tmp_path, "verify": verify}
    _, first = _stream.open_subset_cache(old, idx, mean, sd, options)
    got, second = _stream.open_subset_cache(new, idx, mean, sd, options)
    np.testing.assert_array_equal(np.asarray(got), changed[:, idx])
    assert first["key"] != second["key"] and not second["cache_hit"]
    assert _stream.open_subset_cache(new, idx, mean, sd, options)[1]["cache_hit"]


@pytest.mark.skipif(os.name == "nt", reason="Windows disallows replacing an open file")
def test_mapped_bed_uses_checked_descriptor_when_path_is_replaced(tmp_path, monkeypatch):
    prefix, replacement = tmp_path / "panel", tmp_path / "other"
    calls = np.zeros((5, 3), dtype=np.int8)
    write_plink(Genotypes(calls), prefix)
    write_plink(Genotypes(np.full_like(calls, 2)), replacement)
    memmap = np.memmap

    # Keep np.memmap a type for the readers' isinstance checks.
    class ReplaceBeforeMap(memmap):
        def __new__(cls, *args, **kwargs):
            os.replace(replacement.with_suffix(".bed"), prefix.with_suffix(".bed"))
            return super().__new__(cls, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(np, "memmap", ReplaceBeforeMap)
        gt = read_plink(prefix, mmap=True)
    np.testing.assert_array_equal(np.asarray(gt.G), calls)


@pytest.mark.parametrize("ending", [".npy", "-meta.npz", ".json"])
def test_interrupted_ld_publication_returns_coherent_generation_or_miss(tmp_path, monkeypatch, ending):
    old_r = np.array([[1, 0.2], [0.2, 1]], dtype=np.float32)
    new_r = np.array([[1, -0.5], [-0.5, 1]], dtype=np.float32)
    old_meta = {"fingerprints": np.array([5, 6]), "mean": np.array([0.3, 0.7]),
                "covariates": "original", "n": 2}
    new_meta = {"fingerprints": np.array([7, 8]), "mean": np.array([0.4, 0.5]),
                "covariates": "replacement", "n": 2}
    key = "shared-key"
    old_blocks, new_blocks = [(old_r, np.arange(2))], [(new_r, np.arange(2))]
    cache = _ld8.LDCache(tmp_path)
    cache.put(key, old_blocks, old_meta)
    replace = os.replace

    def interrupt(src, dst):
        if os.fspath(dst) == str(tmp_path / (key + ending)):
            raise OSError("injected cache interruption")
        return replace(src, dst)

    with monkeypatch.context() as patch:
        patch.setattr(_ld8.os, "replace", interrupt)
        with pytest.raises(OSError, match="injected cache interruption"):
            cache.put(key, new_blocks, new_meta)
    got = _ld8.LDCache(tmp_path, mmap=False).get(key)
    if got is not None:
        blocks, meta = got
        np.testing.assert_array_equal(blocks[0][0], old_r)
        np.testing.assert_array_equal(meta["fingerprints"], old_meta["fingerprints"])
    np.testing.assert_array_equal(cache.get(key)[0][0][0], old_r)
    cache.put(key, new_blocks, new_meta)
    blocks, meta = _ld8.LDCache(tmp_path).get(key)
    np.testing.assert_array_equal(blocks[0][0], new_r)
    np.testing.assert_array_equal(meta["fingerprints"], new_meta["fingerprints"])
    assert meta["covariates"] == "replacement"


@pytest.mark.skipif(os.name == "nt", reason="Windows disallows replacing an open cache marker")
def test_ld_read_without_lock_checks_same_publication_after_opening_components(tmp_path, monkeypatch):
    cache = _ld8.LDCache(tmp_path)
    blocks = [(np.eye(2, dtype=np.float32), np.arange(2))]
    meta = {"fingerprints": [5, 6], "mean": [0.3, 0.7], "covariates": "original", "n": 2}
    cache.put("shared", blocks, meta)
    real_lock, real_load = _ld8._key_lock, np.load

    @contextmanager
    def lock(base, *, required=False):
        if required:
            with real_lock(base, required=True):
                yield
        else:
            yield  # a read-only client cannot open the writer's lock

    def load(path, *args, **kwargs):
        if os.fspath(path).endswith(".npy"):
            cache.put("shared", [(np.ones((2, 2), dtype=np.float32), np.arange(2))],
                      {**meta, "covariates": "replacement"})
        return real_load(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(_ld8, "_key_lock", lock)
        patch.setattr(np, "load", load)
        assert _ld8.LDCache(tmp_path).get("shared") is None
    assert _ld8.LDCache(tmp_path).get("shared")[1]["covariates"] == "replacement"


def test_ld_cache_rejects_unverifiable_previous_publications(tmp_path):
    cache = _ld8.LDCache(tmp_path)
    cache.put("old", [(np.eye(2, dtype=np.float32), np.arange(2))],
              {"fingerprints": [5, 6], "mean": [0.3, 0.7], "covariates": "original", "n": 2})
    marker = tmp_path / "old.json"
    layout = json.loads(marker.read_text())
    layout["versions"]["format"] = "mixmogam-ld8-v2"
    marker.write_text(json.dumps(layout))
    assert _ld8.LDCache(tmp_path).get("old") is None


@pytest.mark.parametrize("route", ["python-bed", "python-pgen", "cli-step1"])
def test_known_sources_are_protected_before_writing(tmp_path, route):
    from mixmogam.steps import hratt_step2

    rng = np.random.default_rng(907)
    gt = Genotypes(rng.binomial(2, 0.3, (60, 30)).astype(np.int8),
                   chromosome=np.repeat([1, 2, 3], 10))
    y = rng.normal(size=gt.n_samples)
    prefix = tmp_path / "cohort"
    write_plink(gt, prefix)
    out = tmp_path / "result.tsv"
    if route == "cli-step1":
        pheno = tmp_path / "trait.csv"
        pheno.write_text("sample_id,trait\n" + "".join(f"{i},{v}\n" for i, v in zip(gt.sample_ids, y)))
        original = pheno.read_bytes()
        os.link(pheno, out)
        assert main(["gwas", "--geno", str(prefix), "--pheno", str(pheno),
                     "--save-step1", str(out)]) == 2
        assert pheno.read_bytes() == original
        return
    fit = hratt_step1(y, gt, heritability_method="he")
    if route == "python-pgen":
        for suffix in (".psam", ".pvar", ".pgen"):
            prefix.with_suffix(suffix).write_bytes(b"untouched")
        target = prefix.with_suffix(".pvar")
        sources = [gt, prefix.with_suffix(".pgen")]
    else:
        target = prefix.with_suffix(".bed")
        sources = read_plink(prefix, mmap=True)
    original = target.read_bytes()
    os.link(target, out)
    with pytest.raises(ValueError, match="out paths must be distinct"):
        hratt_step2(fit, sources, out=out)
    assert target.read_bytes() == original
