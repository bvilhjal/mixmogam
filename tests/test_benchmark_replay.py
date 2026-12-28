"""Known-answer and deliberate corruption checks for benchmark reruns."""
import json
from itertools import combinations

import numpy as np
import pytest

from benchmarks import _harness, binary_replay, ldak_kvik_comparison, run_benchmarks


def test_replay_never_imports_results_for_fresh_reference(tmp_path):
    old = tmp_path / 'old'
    panel = old / 'rho0_rep01'
    case = panel / 'unstructured_null'
    case.mkdir(parents=True)
    (panel/'geno.bed').write_bytes(b'panel')
    (panel/'export_check.json').write_text(json.dumps({'files': {'geno.bed': _harness.digest(panel/'geno.bed')}}))
    for f in ('case.json', 'phenotype.txt', 'reference.step1.progress.gz', 'ldak-step1.log',
              'exact.npz', 'hratt.status.json'):
        (case/f).touch()
    out = tmp_path/'fresh'
    out.mkdir()
    cases, used = ldak_kvik_comparison.prepare_rerun(old, out, ['ldak-kvik'], inputs_only=True)
    assert {p.name for p in cases[0].iterdir()} == {'case.json','phenotype.txt'}
    assert len(used) == 4
    (panel/'geno.bed').write_bytes(b'changed')
    with pytest.raises(ValueError, match='export record'):
        ldak_kvik_comparison.prepare_rerun(old, tmp_path, ['exact'])


def test_lost_tests_and_underflow_do_not_count_in_ranks():
    x = _harness.compare_pvalues([.2,.3,.1,0.,.4],[.2,.3,np.nan,.6,1.1])
    assert x['max_abs_log10_error'] == 0 and not x['finite_mask_equal']
    assert x['n_invalid_right'] == 2 and x['n_zero_disagreements'] == 1
    assert x['top100_overlap'] == x['n_comparable'] == 2


def test_conditional_tail_against_all_case_allocations():
    G = np.array([[1, 1], [1, -1], [0, 0], [0, 0], [0, 0], [0, 0]])
    y = np.array([1,1,0,0,0,0])
    expected = []
    for g in G.T:
        d = sum(y[g >= 0])
        counts = np.array([g[list(a)].sum() for a in combinations(np.flatnonzero(g >= 0), d)])
        expected.append(np.mean(abs(counts-counts.mean()) >= abs(g[g >= 0]@y[g >= 0]-counts.mean())))
    np.testing.assert_allclose(binary_replay.conditional(G, y), expected)


def test_driver_skips_oversize_scan_before_allocating(monkeypatch):
    monkeypatch.setattr(run_benchmarks, 'memory_limit', lambda: 16*2**30)
    monkeypatch.setattr(run_benchmarks, 'simulate_genotypes', lambda **k: pytest.fail('oversize allocation'))
    row, = run_benchmarks.bench_scan_scaling([(5000,200000)])
    assert row['status'] == 'skipped_memory' and row['simulation_min_bytes'] == 25_000_000_000


def test_reference_diagnostics_distinguish_caps_from_predictor_count():
    routine = 'Warning, the number of comparison predictors has been reduced to 6000\n'
    assert ldak_kvik_comparison.reference_diagnostics(routine)['fit_status'] == 'ok'
    log = (routine + 'Warning, the heritability is very high, so has been reduced to 0.8000\n'
           + 'Warning, Variational Bayes did not converge after 10 scans\n' * 3
           + 'Warning, excluding Chunk 3\nWarning, will exclude the polygenic contribution\n')
    flags = ldak_kvik_comparison.reference_diagnostics(log)
    assert flags['fit_status'] == 'flagged'
    assert flags['fit_issues'] == 'heritability is very high, did not converge'
    assert flags['offset_excluded'] and flags['chunk_warnings'] == 1
    assert flags['nonconvergence_warnings'] == 3
