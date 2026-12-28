"""Marker-specific LOCO uses the same complete-case sample order as the mean fit."""

import numpy as np
import pytest

from mixmogam.association import gwas
from mixmogam.cli import main
from mixmogam.io.covariates import write_covariates
from mixmogam.io.phenofile import read_phenotypes
from mixmogam.io.plink import read_plink
from tests.test_cli import dataset as dataset


@pytest.mark.parametrize("levels,method", [(None, "bolt-inf"), (2, "bolt-inf"), (3, "bolt-inf"), (3, "hratt")])
def test_marker_covariate_csv_matches_api(dataset, tmp_path, capsys, levels, method):
    gt = read_plink(dataset["prefix"])
    ids = gt.sample_ids
    y = read_phenotypes(dataset["pheno1"]).align(ids, "y")
    # Drop the first person, who is the sole member of an extra group.
    pheno = tmp_path / "subset.txt"
    pheno.write_text("sample_id\ty\n" + "".join(
        f"{s}\t{v:.17g}\n" for s, v in zip(ids[1:], y[1:])))
    rng = np.random.default_rng(42)
    cov = rng.normal(size=(len(ids), 3))
    if levels is None:
        cov[:, 1] = rng.uniform(size=len(ids))
    else:
        cov[1:, 1] = 2 + 3 * (np.arange(len(ids) - 1) % levels)
        cov[0, 1] = 12
    path = tmp_path / "cov.txt"
    write_covariates(str(path), ids[::-1], cov[::-1], names=["first", "Source", "last"])
    out = tmp_path / "scan.csv"
    args = ["gwas", "--geno", dataset["prefix"], "--method", method,
            "--denominator", "marker", "--covar", str(path),
            "--pheno", str(pheno), "--out", str(out)]
    X = cov[1:]
    values = X[:, 1]
    if levels is None:
        args += ["--variance-axis", "Source"]
        options = dict(variance_axis=values)
    else:
        pairs = tmp_path / "pairs.kin0"
        pairs.write_text(f"#IID1 IID2 KINSHIP\n{ids[0]} {ids[1]} 0.25\n"
                         f"{ids[1]} {ids[levels + 1]} 0.25\n")
        args += ["--variance-groups", "Source", "--relatedness", str(pairs)]
        options = dict(variance_groups=values, relatedness=([0], [levels], [.5]))
        if levels == 3:
            X = np.column_stack([X[:, 0], values == 5, values == 8, X[:, 2]])
    assert main(args) == 0
    log = capsys.readouterr().out
    assert f"{method} marker denominator" in log
    assert f"variance {'axis' if levels is None else 'groups'}=Source" in log
    if levels is not None:
        assert "retained pairs=1, excluded during ID alignment=1" in log
    expected = gwas(y[1:], gt.filter_samples(range(1, len(ids))), X=X,
                    method=method, denominator="marker", **options)
    expected.write_csv(str(tmp_path / "api.csv"))
    assert out.read_bytes() == (tmp_path / "api.csv").read_bytes()


@pytest.mark.parametrize("flag,column,expected", [
    ("--variance-axis", "C", "--variance-axis 'C' is not a --covar column"),
    ("--variance-groups", "c", "at most 32 groups"),
])
def test_marker_rejects_bad_column_or_too_many_groups(dataset, tmp_path, capsys, flag, column, expected):
    out = tmp_path / "out.csv"
    assert main(["gwas", "--geno", dataset["prefix"], "--pheno", dataset["pheno1"],
                 "--method", "bolt-inf", "--denominator", "marker",
                 "--covar", str(dataset["tmp"] / "cov.txt"), flag, column,
                 "--out", str(out)]) == 2
    assert expected in capsys.readouterr().err
    assert not out.exists()


_MARKER = ["--method", "bolt-inf", "--denominator", "marker"]


@pytest.mark.parametrize("extra,expected", [
    (["--method", "auto", "--denominator", "marker", "--variance-axis", "x"], "--method hratt or bolt-inf"),
    (_MARKER, "--variance-groups"),
    ([*_MARKER, "--variance-axis", "x", "--variance-groups", "g"], "--variance-axis"),
    ([*_MARKER, "--variance-groups", "g", "--relatedness", "auto"], "--relatedness auto"),
    ([*_MARKER, "--variance-groups", "g", "--trait", "binary"], "--trait"),
    (["--method", "bolt-inf", "--variance-axis", "x", "--denominator", "retrospective"], "--denominator marker"),
    (["--variance-axis", "x"], "--denominator marker"),
    ([*_MARKER, "--variance-groups", "g"], "--covar"),
])
def test_marker_conflicts_rejected_before_io(extra, expected, capsys):
    assert main(["gwas", "--geno", "unused", "--pheno", "unused", "--out", "unused", *extra]) == 2
    assert expected in capsys.readouterr().err
