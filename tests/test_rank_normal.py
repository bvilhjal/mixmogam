"""The rank transform, on its own and as ``transform=`` of every quantitative method."""

import warnings

import numpy as np
import pytest
from scipy import stats

from mixmogam import Genotypes, gwas, hratt_step1, hratt_step2
from mixmogam.cli import main
from mixmogam.io.covariates import read_covariates
from mixmogam.io.phenofile import read_phenotypes
from mixmogam.io.plink import read_plink
from mixmogam.phenotypes import rank_normal
from mixmogam.results import GwasResult
from tests.test_cli import dataset as dataset

N = 400


def test_without_covariates_is_the_blom_transform():
    rng = np.random.default_rng(1)
    y = np.where(rng.random(N) < .3, 0., rng.exponential(size=N))  # ties stay ties
    expected = stats.norm.ppf((stats.rankdata(y) - .375) / (N + .25))
    np.testing.assert_allclose(rank_normal(y), expected - expected.mean(), atol=1e-12)
    np.testing.assert_array_equal(rank_normal(np.exp(3 * y)), rank_normal(y))


def test_groups_with_different_variance_end_on_one_scale():
    rng = np.random.default_rng(2)
    group = np.repeat([0., 1.], N)
    X = np.column_stack([group, rng.normal(size=(2 * N, 20))])
    e = rng.standard_t(5, size=2 * N)
    y = 2 * group + e * np.where(group, 1., 3.)
    t = rank_normal(y, X)
    np.testing.assert_allclose(X.T @ t, 0, atol=1e-9)
    ratio = [v[group == 0].std() / v[group == 1].std() for v in (y, t)]
    assert ratio[0] > 3 and ratio[1] == pytest.approx(1, abs=.1)


def test_covariates_without_an_effect_add_little_noise():
    rng = np.random.default_rng(5)
    X, e = rng.normal(size=(300, 30)), rng.normal(size=300)
    D = np.column_stack([np.ones(300), X])
    adjusted = e - D @ np.linalg.lstsq(D, e, rcond=None)[0]
    # Without shrinkage of the fitted SD this is 0.96.
    assert np.corrcoef(rank_normal(e, X), adjusted)[0, 1]**2 > .98


def test_people_with_equal_traits_and_covariates_stay_tied():
    rng = np.random.default_rng(6)
    y, X = rng.integers(0, 4, size=N), rng.integers(0, 3, size=(N, 1)) / 7
    assert np.unique(np.round(rank_normal(y, X), 9)).size == 12


def test_one_huge_value_neither_dominates_nor_spoils_the_rest():
    rng = np.random.default_rng(3)
    X, y = rng.normal(size=(N, 3)), rng.normal(size=N)
    spoiled = y.copy()
    spoiled[7] = 1e6
    t, clean = rank_normal(spoiled, X), rank_normal(y, X)
    assert np.abs(t).max() < 3.5 * t.std()
    others = np.arange(N) != 7
    assert np.corrcoef(t[others], clean[others])[0, 1] > .98


@pytest.mark.parametrize("y,X,message", [
    (np.repeat([0., 1.], N // 2), None, "three distinct"),
    (np.arange(N) * 2., np.arange(N), "no residual variation"),
    (np.r_[np.nan, np.arange(N - 1)], None, "finite"),
])
def test_rejects_traits_without_ranks(y, X, message):
    with pytest.raises(ValueError, match=message):
        rank_normal(y, X)


@pytest.fixture(scope="module")
def outlier():
    """A trait with one extreme value, whose carrier alone has variant 0."""
    rng = np.random.default_rng(4)
    G = rng.binomial(2, .3, size=(N, 240)).astype(np.int8)
    G[:, 0] = 0
    G[11, 0] = 1
    y = rng.normal(size=N) + G[:, 5:15] @ rng.normal(scale=.2, size=10)
    y[11] = 12.
    return y, Genotypes(G, chromosome=1 + np.arange(240) % 3), rng.normal(size=(N, 2))


@pytest.mark.parametrize("method", ["exact", "bolt-inf", "bolt", "hratt"])
def test_extreme_value_in_every_method(outlier, method):
    y, gt, X = outlier
    with pytest.warns(RuntimeWarning, match=r"largest trait residual is .* In 1 variants"):
        raw = gwas(y, gt, X, method=method)
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*largest trait residual")
        ranked = gwas(y, gt, X, method=method, transform="rank-normal")
        same = gwas(rank_normal(y, X), gt, X, method=method)
    assert raw.p[0] < 5e-8 and ranked.p[0] > 1e-4
    np.testing.assert_array_equal(ranked.p, same.p)
    np.testing.assert_array_equal(ranked.beta, same.beta)
    assert ranked.extra["transform"] == "rank-normal" and "transform" not in raw.extra


def test_multiple_traits_and_step1(outlier):
    y, gt, X = outlier
    Y = np.column_stack([y, y[::-1]])
    for trait, got in zip(Y.T, gwas(Y, gt, X, method="bolt-inf", transform="rank-normal")):
        np.testing.assert_allclose(got.p, gwas(trait, gt, X, method="bolt-inf", transform="rank-normal").p,
                                   rtol=2e-5, atol=3e-8)
    step1 = hratt_step1(y, gt, X, transform="rank-normal")
    got = hratt_step2(step1, gt)
    np.testing.assert_allclose(got.p, gwas(y, gt, X, method="hratt", transform="rank-normal").p, rtol=1e-9)
    assert got.extra["transform"] == "rank-normal"
    with pytest.raises(ValueError, match="must share transform"):
        GwasResult.concat([got, hratt_step2(hratt_step1(rank_normal(y, X), gt, X), gt)])
    with pytest.warns(RuntimeWarning, match="largest trait residual"):
        hratt_step1(y, gt, X)


def test_contract(outlier):
    y, gt, X = outlier
    for bad, message in ((dict(transform="log"), "unknown transform"),
                         (dict(transform="rank-normal", trait="binary"), "without sampling weights"),
                         (dict(transform="rank-normal", sample_weights=np.ones(N)), "without sampling weights")):
        with pytest.raises(ValueError, match=message):
            gwas(y, gt, X, method="hratt", **bad)


def test_cli_matches_api(dataset, tmp_path, capsys):
    gt = read_plink(dataset["prefix"])
    y = read_phenotypes(dataset["pheno1"]).align(gt.sample_ids, "y")
    keep = np.isfinite(y)
    cov = str(dataset["tmp"] / "cov.txt")
    X = read_covariates(cov, sample_ids=gt.sample_ids).values
    base = ["gwas", "--geno", dataset["prefix"], "--pheno", dataset["pheno1"], "--covar", cov]
    assert main([*base, "--method", "hratt", "--transform", "rank-normal", "--out", str(tmp_path / "a.csv")]) == 0
    assert "effects in SD units" in capsys.readouterr().out
    gwas(y[keep], gt.filter_samples(np.flatnonzero(keep)), X[keep], method="hratt",
         transform="rank-normal").write_csv(str(tmp_path / "b.csv"))
    assert (tmp_path / "a.csv").read_bytes() == (tmp_path / "b.csv").read_bytes()
    # The saved step 1 holds the transformed trait.
    assert main([*base, "--transform", "rank-normal", "--save-step1", str(tmp_path / "fit.npz"),
                 "--out", str(tmp_path / "c.csv")]) == 0
    np.testing.assert_allclose(GwasResult.read_csv(tmp_path / "c.csv").p,
                               GwasResult.read_csv(tmp_path / "a.csv").p, rtol=1e-9)
    assert main([*base, "--trait", "binary", "--transform", "rank-normal", "--out", "x.csv"]) == 2
    assert "--transform" in capsys.readouterr().err
