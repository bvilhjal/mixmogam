"""Regression oracles for the December I/O, HM3 and plotting findings."""

from concurrent.futures import ThreadPoolExecutor
import os
import struct
from types import SimpleNamespace

import numpy as np
import pytest

from .bgen_fixture import write_bgen
from mixmogam import Genotypes, cli
from mixmogam._hm3 import build_hm3_map, load_hm3, match_hm3
from mixmogam.io import _genotype_files, iter_genotypes, read_genotypes
from mixmogam.io import bgen, hdf5
from mixmogam.io.covariates import read_covariates, write_covariates
from mixmogam.io.phenofile import read_phenotypes
from mixmogam.io.plink import write_plink
from mixmogam.io.regmap import read_regmap
from mixmogam.plotting import plot_manhattan, plot_qq


def test_bgen_same_timestamp_replacement(tmp_path, monkeypatch):
    pytest.importorskip("bgen_reader")
    monkeypatch.setattr(bgen, "_cache_directory", lambda: tmp_path / "metadata", raising=False)
    path, replacement = tmp_path / "calls.bgen", tmp_path / "replacement.bgen"
    write_bgen(path, ["aa", "bb", "cc"], [("v1", "1", 123, "C", "A", 8,
                                           [(255, 0), (0, 255), (0, 0)], [2, 2, 2])])
    write_bgen(replacement, ["bb", "cc", "aa"], [("v2", "2", 456, "G", "T", 8,
                                                  [(0, 255), (0, 0), (255, 0)], [2, 2, 2])])
    original = bgen.read_bgen(path, hard_call_threshold=1)
    assert original.sample_ids.tolist() == ["aa", "bb", "cc"]
    prev = path.stat()
    assert prev.st_size == replacement.stat().st_size
    os.utime(replacement, ns=(prev.st_atime_ns, prev.st_mtime_ns))
    os.replace(replacement, path)
    with ThreadPoolExecutor(2) as pool:
        reads = list(pool.map(lambda _: bgen.read_bgen(path, hard_call_threshold=1), range(2)))
    gt = reads[0]
    dosage = next(bgen.iter_bgen_dosages(path, backend="reader"))
    assert gt.sample_ids.tolist() == dosage.sample_ids.tolist() == ["bb", "cc", "aa"]
    assert gt.variant_ids.tolist() == dosage.variant_ids.tolist() == ["v2"]
    assert gt.position.tolist() == dosage.position.tolist() == [456]
    assert gt.allele1.tolist() == dosage.allele1.tolist() == ["T"]
    assert gt.G[:, 0].tolist() == dosage.values[:, 0].tolist() == [1, 2, 0]
    np.testing.assert_array_equal(reads[1].G, gt.G)
    np.testing.assert_array_equal(reads[1].sample_ids, gt.sample_ids)
    assert len(list((tmp_path / "metadata").iterdir())) == 2


@pytest.mark.parametrize("backend", ["auto", "reader"])
def test_bgen_warns_on_oxford_id_override(tmp_path, monkeypatch, backend):
    if backend == "reader":
        pytest.importorskip("bgen_reader")
        monkeypatch.setattr(bgen, "_cache_directory", lambda: tmp_path / "metadata", raising=False)
    path, sample = tmp_path / "calls.bgen", tmp_path / "calls.sample"
    write_bgen(path, ["a", "b"], [("v1", "1", 10, "C", "A", 8, [(255, 0), (0, 0)], [2, 2])])
    sample.write_text("ID\n0\nb\na\n", encoding="utf-8")
    with pytest.warns(UserWarning, match="disagree with embedded"):
        gt = next(bgen.iter_bgen_dosages(path, sample_path=sample, backend=backend))
    assert gt.sample_ids.tolist() == ["b", "a"]
    assert gt.values[:, 0].tolist() == [0, 2]


def test_external_pgen_index_and_exact_primary_suffix(tmp_path, capsys):
    pgenlib = pytest.importorskip("pgenlib")
    pgen = tmp_path / "panel.PGEN"
    with pgenlib.PgenWriter(bytes(pgen), 5, variant_ct=2, nonref_flags=False) as writer:
        writer.append_biallelic(np.array([0, 1, 2, -9, 0], np.int8))
        writer.append_biallelic(np.array([2, 1, 2, 1, 0], np.int8))
    packed = pgen.read_bytes()
    assert packed[:3] == b"\x6c\x1b\x10"
    first, = struct.unpack_from("<Q", packed, 12)
    pgi = tmp_path / "panel.PGEN.pgi"
    payload = packed[:2] + b"\x30" + packed[3:12] + struct.pack("<Q", 3) + packed[20:first]
    pgi.write_bytes(payload)
    pgen.write_bytes(packed[:2] + b"\x20" + packed[first:])
    pgen.with_suffix(".pvar").write_text("#CHROM\tPOS\tID\tREF\tALT\n1\t101\trs1\tA\tG\n2\t202\trs2\tC\tT\n")
    pgen.with_suffix(".psam").write_text("#IID\ns0\ns1\ns2\ns3\ns4\n")
    files = _genotype_files(str(pgen), "pgen")
    assert [str(files[0]), str(files[-1])] == [str(pgen), str(pgi)]
    expected = [[0, 2], [1, 1], [2, 2], [-1, 1], [0, 0]]
    np.testing.assert_array_equal(read_genotypes(pgen).G, expected)
    np.testing.assert_array_equal(np.column_stack([np.asarray(gt.G) for gt in iter_genotypes(pgen)]), expected)
    out = tmp_path / "alias.tsv"
    os.link(pgi, out)
    code = cli.main(["hm3", "match", "--geno", str(pgen), "--out", str(out), "--min-maf", "0"])
    assert code == 2 and pgi.read_bytes() == payload
    assert "input" in capsys.readouterr().err


@pytest.mark.parametrize("suffix, fmt", [("BED", "plink"), ("TPED", "tped"), ("GENO", "eigenstrat")])
def test_primary_path_casing_and_utf8_companions(tmp_path, suffix, fmt):
    path = tmp_path / f"panel.{suffix}"
    if fmt == "plink":
        prefix = path.with_suffix("")
        write_plink(Genotypes([[0], [2]], sample_ids=["sø1", "sø2"]), prefix)
        path.with_suffix(".bed").rename(tmp_path / "move.bed").rename(path)
    elif fmt == "tped":
        path.with_suffix(".tfam").write_text("0 sø1\n0 sø2\n", encoding="utf-8")
        path.write_text("1 rs1 0 11 G G A A\n", encoding="utf-8")
    else:
        path.with_suffix(".ind").write_text("sø1 U p\nsø2 U p\n", encoding="utf-8")
        path.with_suffix(".snp").write_text("rs1 1 0 11 A G\n", encoding="utf-8")
        path.write_text("02\n", encoding="utf-8")
    assert _genotype_files(str(path), fmt)[0] == str(path)
    gt = read_genotypes(path)
    assert gt.sample_ids.tolist() == ["sø1", "sø2"]
    np.testing.assert_array_equal(gt.G, [[0], [2]])


@pytest.mark.parametrize("defect", ["row", "sample", 256, 265])
def test_hdf5_v1_validates_each_group_before_narrowing(tmp_path, defect):
    h5py = pytest.importorskip("h5py")
    path = tmp_path / "legacy.h5"
    with h5py.File(path, "w") as fh:
        fh["indiv_data/indiv_ids"] = [b"s1", b"s2"]
        fh["genot_data/chrom_1/raw_snps"] = [[0]] if defect == "sample" else [[0, 1]]
        fh["genot_data/chrom_1/positions"] = [101, 102] if defect == "row" else [101]
        fh["genot_data/chrom_2/raw_snps"] = [[0, 1], [1, 2]] if defect == "row" else [[0, defect if isinstance(defect, int) else 1]]
        fh["genot_data/chrom_2/positions"] = [201]
    with pytest.raises(ValueError, match="call shape" if isinstance(defect, str) else "hard calls"):
        hdf5.read_hdf5(path)


def test_hdf5_utf8_roundtrip_and_chunk_aligned_slabs(tmp_path, monkeypatch):
    h5py = pytest.importorskip("h5py")
    path = tmp_path / "calls.h5"
    n, m = 5, 6
    gt = Genotypes(np.arange(n * m).reshape(n, m) % 4 - 1, sample_ids=["sø1", "a", "b", "c", "d"],
                   chromosome=["chrø"] * m, variant_ids=[f"ä{j}" for j in range(m)],
                   allele1=["Å"] * m, allele2=["G"] * m)
    monkeypatch.setattr(hdf5, "_IO_WORK_BYTES", 16)
    hdf5.write_hdf5(gt, path, chunk=4)
    with h5py.File(path) as fh:
        assert fh["genotypes"].chunks[1] == 3
    back = hdf5.read_hdf5(path)
    for key in ("G", "sample_ids", "chromosome", "variant_ids", "allele1", "allele2"):
        np.testing.assert_array_equal(getattr(back, key), getattr(gt, key))

    with h5py.File(path, "a") as fh:
        del fh["genotypes"]
        fh.create_dataset("genotypes", data=gt.G, chunks=(n, 4))
    validate = Genotypes._validate
    widths = []

    def track_slab(calls):
        widths.append(calls.shape[1])
        return validate(calls)

    monkeypatch.setattr(Genotypes, "_validate", staticmethod(track_slab))
    np.testing.assert_array_equal(hdf5.read_hdf5(path).G, gt.G)
    assert widths == [4, 2, m]


def test_hdf5_write_protects_existing_file_and_hard_link(tmp_path):
    pytest.importorskip("h5py")
    source, dest = tmp_path / "source.h5", tmp_path / "dest.h5"
    hdf5.write_hdf5(Genotypes([[0]]), source)
    os.link(source, dest)
    with pytest.raises(ValueError, match="[Cc]ompression"):
        hdf5.write_hdf5(Genotypes([[2]]), dest, compression="made-up")
    assert hdf5.read_hdf5(source).G.item() == hdf5.read_hdf5(dest).G.item() == 0
    hdf5.write_hdf5(Genotypes([[2]]), dest)
    assert hdf5.read_hdf5(source).G.item() == 0 and hdf5.read_hdf5(dest).G.item() == 2


def test_regmap_nucleotides_with_iupac_and_partial_missing(tmp_path):
    path = tmp_path / "regmap.csv"
    path.write_text("Chromosome,Position,ref,å,b,c,d,e\n1,101,A/A,R,Y,A/.,B,G\n", encoding="utf-8")
    # A/G and C/T count one and two non-A alleles. B and A/. are missing.
    gt = read_regmap([path], data_format="nucleotides", reference="ref", sample_ids=["e", "d", "c", "b", "å"])
    assert gt.sample_ids.tolist() == ["e", "d", "c", "b", "å"]
    assert gt.G[:, 0].tolist() == [1, -1, -1, 2, 1]


@pytest.mark.parametrize("reference", ["NA", "A/G", "R", "A/."])
def test_regmap_refuses_uncertain_reference(tmp_path, reference):
    path = tmp_path / "regmap.csv"
    path.write_text(f"Chromosome,Position,ref,a,b,c\n1,101,{reference},A,G,A/G\n")
    with pytest.raises(ValueError, match="reference call.*known allele"):
        read_regmap([path], data_format="nucleotides", reference="ref")


@pytest.mark.parametrize("row, message", [("1,1,2,1", "0/1 and"), ("1,1,0", "expected 4"), ("1,1,0,1,0", "expected 4")])
def test_regmap_checks_binary_range_and_width_of_subset_rows(tmp_path, row, message):
    path = tmp_path / "regmap.csv"
    path.write_text(f"Chromosome,Position,a,b\n{row}\n")
    with pytest.raises(ValueError, match=message):
        read_regmap([path], data_format="binary", sample_ids=["a"])


def test_regmap_column_lookup_preserves_reversed_order(tmp_path):
    n = 2000
    samples = [f"s{i}" for i in range(n)]
    expected = np.arange(n) % 3
    path = tmp_path / "regmap.csv"
    path.write_text("Chromosome,Position," + ",".join(samples) + "\n1,1," + ",".join(expected.astype(str)) + "\n")
    gt = read_regmap([path], sample_ids=samples[::-1])
    assert gt.sample_ids.tolist() == samples[::-1]
    np.testing.assert_array_equal(gt.G[:, 0], expected[::-1])


def _map_data():
    return dict(chr=[1, 1, 2, 1], pos=[100, 100, 200, 101], pos_hg38=[1000, 1001, 2000, 1000],
                a0=["A", "A", "A", "A"], a1=["G", "C", "C", "T"], rsid=["rs5", "rs6", "rs5", "rs7"])


def test_hm3_uses_the_active_site_group(tmp_path):
    path = tmp_path / "hm3.npz"
    build_hm3_map(_map_data(), path)
    gt = Genotypes([[1, 1, 1, 1]], chromosome=[1] * 4, position=[1000, 1000, 1000, 1001],
                   variant_ids=["first", "second", "rs6", "third"],
                   allele1=["A"] * 4, allele2=["C", "T", "C", "C"])
    idx, report = match_hm3(gt, map=path, build="GRCh38", min_maf=0)
    assert idx.tolist() == [1, 3]
    assert report["dropped"]["rsID and position name different HM3 variants"] == 1


def test_hm3_selects_rsid_candidate_on_query_chromosome(tmp_path):
    path = tmp_path / "hm3.npz"
    build_hm3_map(_map_data(), path)
    gt = Genotypes([[1]], chromosome=[2], position=[0], variant_ids=["rs5"], allele1=["A"], allele2=["C"])
    idx, _ = match_hm3(gt, map=path, build="rsid", min_maf=0)
    assert idx.tolist() == [0]


@pytest.mark.parametrize("column, value, message", [
    ("rsid", "rs4294967296", "uint32"), ("pos", 2**32, "positions"), ("pos_hg38", 2**32, "positions"),
    ("pos_hg38", 2**31 + 100, "position deltas"),
])
def test_hm3_map_rejects_coordinate_and_id_overflows(tmp_path, column, value, message):
    data = _map_data()
    data[column][0] = value
    path = tmp_path / "hm3.npz"
    with pytest.raises(ValueError, match=message):
        build_hm3_map(data, path)
    assert not path.exists()


def test_hm3_empty_map_and_position_carry(tmp_path):
    path = tmp_path / "hm3.npz"
    with pytest.raises(ValueError, match="empty"):
        build_hm3_map({name: [] for name in _map_data()}, path)
    np.savez(path, **{k: np.array([], dtype=int) for k in ("chr", "dpos37", "d38", "rsid", "alleles")})
    with pytest.raises(ValueError, match="empty"):
        load_hm3(path)
    build_hm3_map(_map_data(), path)
    gt = Genotypes([[1]], chromosome=[1], position=[2**32 + 200])
    with pytest.raises(ValueError, match="positions"):
        match_hm3(gt, map=path, build="GRCh37", min_maf=0)


def test_manhattan_ignores_nan_and_uses_grouped_extents():
    pytest.importorskip("matplotlib").use("Agg")
    plt = pytest.importorskip("matplotlib.pyplot")
    result = SimpleNamespace(p=np.array([0.01, np.nan, 0.1, 0.5]), chromosome=[1, 1, 2, 1],
                             position=[200, 180, 400, 100], variant_ids=["a", "b", "c", "d"])
    fig, ax = plt.subplots()
    try:
        plot_manhattan(result, ax=ax, bonferroni=False, suggestive=None, highlight=[1, 3])
        np.testing.assert_array_equal(ax.collections[0].get_offsets()[:, 0], [100, 0])
        np.testing.assert_array_equal(ax.get_xticks(), [50, 102])
        assert ax.collections[-1].get_offsets().shape == (1, 2)
        assert sorted(label.get_text() for label in ax.texts) == ["a", "c", "d"]
        ax.clear()
        result.p[:] = np.nan
        plot_manhattan(result, ax=ax)
        assert not len(ax.collections)
        assert ax.texts[0].get_text() == "No valid p-values"
    finally:
        plt.close(fig)


def test_qq_lambda_uses_only_plotted_values():
    pytest.importorskip("matplotlib").use("Agg")
    plt = pytest.importorskip("matplotlib.pyplot")
    fig, ax = plt.subplots()
    try:
        plot_qq(np.array([0.5, -1, -1, np.nan, np.inf, 2]), ax=ax)
        assert ax.collections[-1].get_offsets().shape == (1, 2)
        assert ax.texts[-1].get_text().endswith("1.00")
    finally:
        plt.close(fig)


def test_plink_unrepresentable_id_and_staged_write(tmp_path, monkeypatch):
    prefix = tmp_path / "calls"
    orig = Genotypes([[0]], sample_ids=["first"])
    write_plink(orig, prefix)
    expected = {p: p.read_bytes() for p in tmp_path.iterdir()}
    with pytest.raises(ValueError, match="whitespace"):
        write_plink(Genotypes([[1]], sample_ids=["north west"]), prefix)
    assert {p: p.read_bytes() for p in tmp_path.iterdir()} == expected

    from mixmogam._packed import PackedCalls

    def fail(*args):
        raise OSError("injected BED encoding failure")

    monkeypatch.setattr(PackedCalls, "pack", fail)
    with pytest.raises(OSError, match="injected BED encoding failure"):
        write_plink(Genotypes([[2]], sample_ids=["second"]), prefix)
    assert {p: p.read_bytes() for p in tmp_path.iterdir()} == expected


def test_plink_replaces_symlink_without_overwriting_target(tmp_path):
    source, dest = tmp_path / "source", tmp_path / "dest"
    write_plink(Genotypes([[0]], sample_ids=["first"]), source)
    dest.with_suffix(".fam").symlink_to(source.with_suffix(".fam"))
    write_plink(Genotypes([[2]], sample_ids=["second"]), dest)
    assert not dest.with_suffix(".fam").is_symlink()
    assert read_genotypes(source).sample_ids.tolist() == ["first"]
    assert read_genotypes(dest).sample_ids.tolist() == ["second"]


def test_covariate_empty_ids_subset_and_atomic_gzip_write(tmp_path):
    source, dest = tmp_path / "source.tsv.gz", tmp_path / "dest.tsv.gz"
    write_covariates(source, ["sø1"], [0.25])
    assert read_covariates(source, sample_ids=[]).values.shape == (0, 1)
    os.link(source, dest)
    write_covariates(dest, ["sø1"], [0.5])
    assert read_covariates(source).values.item() == 0.25
    assert read_covariates(dest).values.item() == 0.5
    with pytest.raises(ValueError, match="non-empty"):
        write_covariates(dest, [""], [0.75])
    assert read_covariates(dest).values.item() == 0.5
    blank = tmp_path / "blank.tsv"
    blank.write_text("sample_id\tcov1\n\t2\n")
    with pytest.raises(ValueError, match="non-empty"):
        read_covariates(blank, format="wide")


def test_long_phenotype_refuses_duplicate_value_header(tmp_path):
    path = tmp_path / "pheno.csv"
    path.write_text("phenotype_id,sample_id,value,Value\nheight,sø1,1,2\n", encoding="utf-8")
    with pytest.raises(ValueError, match="exactly one value"):
        read_phenotypes(path)


def test_plink_rolls_back_fam_and_bim_when_bed_replace_fails(tmp_path, monkeypatch):
    prefix = tmp_path / "panel"
    gt1 = Genotypes(np.array([[0, 2], [2, 0]], dtype="i1"),
                    sample_ids=["a", "b"], variant_ids=["rs1", "rs2"],
                    chromosome=["1", "1"], position=[10, 20])
    gt2 = Genotypes(np.array([[2, 0], [0, 2]], dtype="i1"),
                    sample_ids=["c", "d"], variant_ids=["rs9", "rs8"],
                    chromosome=["2", "2"], position=[30, 40])
    write_plink(gt1, prefix)
    orig = os.replace

    def fail_bed(src, dst):
        if str(dst).endswith(".bed") and ".bak." not in str(src):
            raise PermissionError("injected")
        return orig(src, dst)

    monkeypatch.setattr(os, "replace", fail_bed)
    with pytest.raises(PermissionError):
        write_plink(gt2, prefix)
    monkeypatch.setattr(os, "replace", orig)
    reloaded = read_genotypes(prefix)
    assert reloaded.sample_ids.tolist() == ["a", "b"]
    assert reloaded.variant_ids.tolist() == ["rs1", "rs2"]
    np.testing.assert_array_equal(np.asarray(reloaded.G), np.asarray(gt1.G))
