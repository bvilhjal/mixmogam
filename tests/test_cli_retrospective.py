"""The experimental denominator is explicit and uses the API's sample order."""

import pytest

from mixmogam.association import gwas
from mixmogam.cli import main
from mixmogam.io.phenofile import read_phenotypes
from mixmogam.io.plink import read_plink
from tests.test_cli import dataset as dataset


@pytest.mark.parametrize("source", [None, "kin0", "grm.sp"])
def test_retrospective_csv_matches_api(dataset, tmp_path, capsys, source):
    gt = read_plink(dataset["prefix"])
    y = read_phenotypes(dataset["pheno1"]).align(gt.sample_ids, "y")
    out = tmp_path / "scan.csv"
    args = ["gwas", "--geno", dataset["prefix"], "--method", "bolt-inf",
            "--denominator", "retrospective", "--out", str(out)]
    pheno = dataset["pheno1"]
    kwargs = {}
    if source:
        # One pair loses a member at complete-case selection, another falls
        # below the requested threshold. Compare the survivor by row index.
        missing, a, b, c = gt.sample_ids[:4]
        gt = gt.filter_samples(range(1, gt.n_samples))
        y = y[1:]
        pheno = tmp_path / "subset.txt"
        pheno.write_text("sample_id\ty\n" + "".join(
            f"{sid}\t{v:.17g}\n" for sid, v in zip(gt.sample_ids, y)))
        pairs = tmp_path / f"pairs.{source}"
        if source == "kin0":
            pairs.write_text(f"#IID1 IID2 KINSHIP\n{a} {b} 0.25\n{b} {c} 0.05\n{missing} {a} 0.25\n")
        else:
            (tmp_path / "pairs.grm.id").write_text(f"0 {c}\n0 {b}\n0 {a}\n0 {missing}\n")
            pairs.write_text("1 2 0.5\n0 1 0.1\n2 3 0.5\n")
        args += ["--relatedness", str(pairs), "--relatedness-threshold", "0.1"]
        kwargs = dict(relatedness=([0], [1], [0.5]))
    assert main([*args, "--pheno", str(pheno)]) == 0
    log = capsys.readouterr().out
    assert "retrospective" in log
    if source:
        assert "retained pairs=1, excluded during ID alignment=1" in log
    else:
        assert "assuming unrelated samples" in log
    expected = gwas(y, gt, method="bolt-inf", denominator="retrospective", **kwargs)
    expected.write_csv(str(tmp_path / "api.csv"))
    assert out.read_bytes() == (tmp_path / "api.csv").read_bytes()


def test_retrospective_protects_grm_ids(dataset, tmp_path, capsys):
    base = tmp_path / "pairs"
    base.with_suffix(".grm.sp").touch()
    ids = base.with_suffix(".grm.id")
    ids.write_text("0 sample\n")
    assert main(["gwas", "--geno", dataset["prefix"], "--pheno", dataset["pheno1"],
                 "--method", "bolt-inf", "--denominator", "retrospective",
                 "--relatedness", str(base), "--out", str(ids)]) == 2
    assert "distinct" in capsys.readouterr().err
    assert ids.read_text() == "0 sample\n"


_UNREAD = ["gwas", "--geno", "unused", "--pheno", "unused", "--out", "unused"]


@pytest.mark.parametrize("method", [None, "auto", "hratt", "bolt", "exact"])
def test_retrospective_requires_explicit_bolt_inf(capsys, method):
    options = [] if method is None else ["--method", method]
    assert main([*_UNREAD, "--denominator", "retrospective", "--relatedness", "pairs.kin0", *options]) == 2
    assert "--method bolt-inf" in capsys.readouterr().err


def test_bolt_inf_pairs_require_retrospective(capsys):
    assert main([*_UNREAD, "--method", "bolt-inf", "--relatedness", "pairs.kin0"]) == 2
    assert "--denominator retrospective" in capsys.readouterr().err


@pytest.mark.parametrize("flag,value", [
    ("--relatedness", "auto"), ("--relatedness-threshold", "0.05"),
    ("--relatedness-correction", "auto"), ("--kinship-variants", "v.txt"),
    ("--trait", "binary"), ("--binary-coding", "0/1"), ("--weights", "w.txt"),
    ("--model-snps", "auto"), ("--model-snps-stream", "off"), ("--stage1", "enet"),
])
def test_retrospective_rejects_conflicts_before_reading_files(capsys, flag, value):
    assert main([*_UNREAD, "--method", "bolt-inf", "--denominator", "retrospective", flag, value]) == 2
    assert flag in capsys.readouterr().err
