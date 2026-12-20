"""Known-truth summaries, block contracts and sample axes."""

import numpy as np
import pytest

from mixmogam import Genotypes, GwasResult, LMM, gwas, gwas_by_group
from mixmogam.twostep import bolt_inf


@pytest.mark.parametrize("name", ["power_analysis", "locus_summary"])
def test_causal_indices_masks_and_windows(name):
    result = GwasResult([1, 1, 1], np.array([10, 25, 1000], dtype=np.uint32), [.8, .001, .7])
    summarize = getattr(result, name)
    far = summarize([False, False, True], window=50)
    assert far == summarize([2], window=50)
    assert far["n_causal"] == 1 and far["power"] == 0
    if name == "locus_summary":
        assert far["fdr"] == 1
    assert summarize([0], window=15)["power"] == 1
    assert summarize([], window=50)["n_causal"] == 0
    for invalid in ([-1], [3], [0, 0], [1.5], [True], [[0]], True):
        with pytest.raises(ValueError, match="causal"):
            summarize(invalid, window=50)
    with pytest.raises(ValueError, match="window"):
        summarize([0], window=-1)


@pytest.mark.parametrize("key, value", [("effect_method", "one-step-logistic"),
                                       ("trait", "binary"), ("method", "bolt"),
                                       ("statistic", "chi2"), ("use_mixture", True)])
def test_incompatible_result_blocks(key, value):
    a = GwasResult([1], [10], [.8], n=10)
    b = GwasResult([1], [12], [.1], n=10, extra={key: value})
    for parts in ([a, b], [b, a]):
        with pytest.raises(ValueError, match=key):
            GwasResult.concat(parts)


def test_late_block_binary_counts():
    a = GwasResult([1], [10], [.8], extra={"null_converged": True})
    b = GwasResult([1], [12], [.1], extra={"n_exact": 1, "n_sparse_approx": 0,
                                          "null_converged": False, "spa_unavailable": {"unresolved_root": 1}})
    for parts in ([a, b], [b, a]):
        extra = GwasResult.concat(parts).extra
        assert extra["n_exact"] == 1 and not extra["null_converged"]
        assert extra["spa_unavailable"] == {"unresolved_root": 1}


@pytest.mark.parametrize("shape", [(12, 2), (2, 12, 1), (1, 24)])
def test_phenotype_sample_axis(shape):
    rng = np.random.default_rng(42)
    gt = Genotypes(rng.binomial(2, .4, (24, 48)).astype("i1"), chromosome=np.arange(48) % 2)
    y = rng.normal(size=24).reshape(shape)
    groups = np.arange(24) % 2
    for method, args in [(gwas, (y, gt)), (gwas_by_group, (y, gt, groups)),
                         (bolt_inf, (y, gt)), (LMM, (y,))]:
        with pytest.raises(ValueError, match="sample|one-dimensional"):
            method(*args)
    assert gwas(y.reshape(-1, 1), gt).p.shape == (48,)
