#!/usr/bin/env python
"""Rebuild manuscript displays from current and explicitly historical evidence.

No phenotypes are simulated here. The invalid external-program comparison is
excluded; its source archive remains unchanged for provenance.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE.parent / 'benchmarks/results'
GEOMETRY = RES / '20261003-manuscript-geometry/summary.csv'
CAL = RES / '20261003T081812Z-structure-calibration/structure_calibration.csv'
SIM = RES / '20261003T122520Z-sim-study/sim_study.csv'
WIDTH = 135 / 25.4
EXACT, INF, HRATT = ('#0072B2', 'o'), ('#009E73', 's'), ('#CC79A7', 'D')

sys.path.insert(0, os.environ.get(
    'FIGKIT', str(HERE.parents[1] / 'agent-skills/skills/publication-figure')))
import figkit as fk  # noqa: E402


def rows(path):
    with path.open(newline='') as fh:
        return list(csv.DictReader(fh))


def panel(ax, letter, title=''):
    """Align the panel heading with the plot at the native print size."""
    location = dict(xy=(0, 1), xycoords='axes fraction', textcoords='offset points')
    ax.annotate(letter, xytext=(0, 5), fontsize=8, fontweight='bold',
                gid='panel-label', **location)
    if title:
        ax.annotate(title, xytext=(11, 5), fontsize=7, **location)


def save(fig, stem, legend, panels, archive, *, png=False):
    """Export a checked vector figure and a worksheet for each panel."""
    path = HERE / 'figures' / f'{stem}.pdf'
    fk.save(fig, path, legend=legend, proofs=False)
    workbook = path.parent / 'source_data' / f'{stem}.xlsx'
    source = fk.source_data(workbook, {k: pd.DataFrame(v) for k, v in panels.items()},
                            note=archive)
    outputs = [path, path.with_suffix('.legend.md')]
    outputs.extend(source if isinstance(source, list) else [source])
    proofs = os.environ.get('PROOFS')
    if proofs:
        fk.save(fig, Path(proofs) / path.name, legend=legend)
    if png:
        preview = path.with_suffix('.png')
        fig.savefig(preview, dpi=300)
        outputs.append(preview)
    plt.close(fig)
    return outputs


def geometry():
    """Table rows of the known-covariance experiment; make_paper_figures.py draws its figure."""
    data = rows(GEOMETRY)
    names = [('exact', 'Exact denominator'), ('constant', 'One calibration constant'),
             ('spectral', 'Calibrated rank-4 + bulk')]
    lines = []
    for theta in (0.0, 0.05, 0.2):
        for method, label in names:
            part = [next(r for r in data if float(r['theta']) == theta and
                         r['method'] == method and r['bin'] == b) for b in ('all', 'q1', 'q5')]
            all_, lo, hi = part
            short_label = {'exact': 'Exact', 'constant': 'Scalar', 'spectral': 'Spectral, rank 4'}[method]
            lines.append(f"{theta:g} & {short_label} & "
                         f"{100*float(all_['analytic_fpr_01']):.2f} & "
                         f"{100*float(all_['empirical_fpr_01']):.2f} $\\pm$ {100*float(all_['mc_se']):.2f} & "
                         f"{100*float(lo['analytic_fpr_01']):.2f} & {100*float(hi['analytic_fpr_01']):.2f} \\\\")
        if theta != .2:
            lines.append(r'\midrule')
    (HERE / 'tables/geometry.tex').write_text('\n'.join(lines) + '\n')


def historical_calibration():
    from scipy import stats

    data = [r for r in rows(CAL) if r['dataset'] == 'sim_strong']
    methods = [('exact', 'Exact LOCO', EXACT, '-'),
               ('bolt-inf', 'Infinitesimal, constant', INF, '--'),
               ('bolt-inf-spectral', 'Infinitesimal, spectral', ('#D55E00', '^'), '-.'),
               ('kvik', 'HRATT', HRATT, ':')]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 56 / 25.4))
    fig.subplots_adjust(left=.12, right=.985, bottom=.31, top=.87, wspace=.37)
    q = np.arange(1, 6)
    lines = []
    panels = {'a': [], 'b': []}
    for k, (method, label, (color, marker), linestyle) in enumerate(methods):
        groups = [[r for r in data if r['method'] == method and r['bin'] == f'q{i}'] for i in q]
        for letter, ax, field, mult in zip(panels, axes, ['lambda_gc', 'fpr_01'], [1, 100]):
            values = [np.array([float(r[field]) for r in g]) * mult for g in groups]
            assert all(v.size == 6 for v in values)
            means = [v.mean() for v in values]
            intervals = [stats.t.ppf(.975, v.size - 1) * v.std(ddof=1) / np.sqrt(v.size) for v in values]
            x = q + .035 * (k - 1.5)
            ax.errorbar(x, means, yerr=intervals, color=color, linestyle=linestyle,
                        marker=marker, ms=3, capsize=1.5, lw=.75, label=label)
            for i, position, group, variants, mean_value, half in zip(q, x, groups, values, means, intervals):
                for replicate, value in zip(group, variants):
                    panels[letter].append(dict(method=method, quintile=i, plot_x=position,
                                               replicate=int(replicate['rep']), value=value,
                                               mean=mean_value, lower_95=mean_value-half,
                                               upper_95=mean_value+half))
        all_ = [r for r in data if r['method'] == method and r['bin'] == 'all']
        def mean(g, field): return np.mean([float(r[field]) for r in g])
        lines.append(f"{label} & {mean(all_, 'lambda_gc'):.2f} & "
                     f"{mean(groups[0], 'lambda_gc'):.2f} & {mean(groups[-1], 'lambda_gc'):.2f} & "
                     f"{100*mean(groups[0], 'fpr_01'):.2f} & {100*mean(groups[-1], 'fpr_01'):.2f} \\\\")
    for ax in axes:
        ax.axhline(1, color='0.45', ls=':', lw=.8)
        ax.set_xticks(q)
        ax.grid(axis='y')
    axes[0].set_ylabel('Genomic inflation factor')
    axes[1].set_ylabel('Rejection rate (%)')
    panel(axes[0], 'a', 'Median statistic')
    panel(axes[1], 'b', 'Nominal 1% test')
    fig.supxlabel('Structure-loading quintile', y=.165, fontsize=7)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=2, loc='lower center', bbox_to_anchor=(.5, .005))
    outputs = save(fig, 'calibration', (
        'Fig. S2 | Historical strong-structure diagnostics by variant quintile. '
        'a, Genomic inflation factor. b, Rejection at the nominal 1% level, in percent. '
        'Points are means over six phenotype replicates on one genotype panel, '
        'with error bars giving 95% Student-t intervals. Dotted lines indicate the reference on '
        'each scale. Only mixmogam results from the historical archive are shown.'
    ), panels, f'{CAL.parent.name}/{CAL.name}. Sheet a is λ GC and sheet b is percent. '
               'The reference is 1 on each scale.')
    (HERE / 'tables/calibration.tex').write_text('\n'.join(lines) + '\n')
    return outputs


def historical_s2():
    data = [r for r in rows(SIM) if r['scenario'] == 'S2_structure']
    methods = [('scan_lm_nok', 'Linear model', ('#D55E00', '^'), '--'),
               ('scan_lmm_exact_f32', 'LMM, no LOCO', ('#6b6a64', 's'), ':'),
               ('scan_lmm_loco_exact', 'Exact LOCO', EXACT, '-'),
               ('scan_lmm_loco_exact_pc1', 'Exact LOCO + PC1', ('#009E73', 'D'), '-.')]
    fig, ax = plt.subplots(figsize=(WIDTH, 53 / 25.4))
    fig.subplots_adjust(left=.115, right=.98, bottom=.32, top=.97)
    lines, records = [], []
    for i, (method, label, (color, marker), linestyle) in enumerate(methods):
        part = [r for r in data if r['method'] == method]
        lo = np.array([float(r['chi2_null_low']) for r in part])
        hi = np.array([float(r['chi2_null_top1']) for r in part])
        assert len(part) == 3
        ax.plot([0, 1], [lo.mean(), hi.mean()], marker=marker, ms=3, lw=.8,
                linestyle=linestyle, color=color, label=label)
        for x, group, values in ((0, 'Bottom half', lo), (1, 'Top 1%', hi)):
            position = x + .02 * (i - 1.5)
            ax.scatter(np.full(3, position), values, marker=marker, color=color,
                       s=4, linewidths=0, alpha=.55)
            for replicate, value in zip(part, values):
                records.append(dict(method=method, loading_group=group, seed=int(replicate['seed']),
                                    plot_x=position, mean_plot_x=x, seed_mean_chi2=value,
                                    across_seed_mean_chi2=values.mean()))
        def mean(key): return np.mean([float(r[key]) for r in part])
        lines.append(f"{label} & {mean('lambda_null'):.2f} & {lo.mean():.2f} & {hi.mean():.2f} & "
                     f"{mean('n_false_loci'):.2f} & {mean('power'):.2f} \\\\")
    ax.axhline(1, color='0.45', ls=':', lw=.8)
    ax.set_xticks([0, 1], ['Bottom half', 'Top 1%'])
    ax.set_yscale('log')
    ax.set_yticks([.5, 1, 2, 5, 10, 20, 50], ['0.5', '1', '2', '5', '10', '20', '50'])
    ax.set_xlim(-.2, 1.2)
    ax.set_xlabel('Environmental loading among QTL-free-block SNPs')
    ax.set_ylabel('Mean χ² (log scale)')
    fig.legend(loc='lower center', ncol=4, bbox_to_anchor=(.5, .025))
    ax.grid(axis='y')
    outputs = save(fig, 's2_loading', (
        'Fig. S3 | PC adjustment reduces the historical environmental-loading gradient. '
        'Large symbols and lines show means of the null mean χ² in QTL-free blocks. '
        'Small symbols show three simulation seeds with a small horizontal offset. '
        'The vertical axis is logarithmic and the dotted line marks χ² = 1.'
    ), {'S3': records}, f'{SIM.parent.name}/{SIM.name}, S2_structure.')
    (HERE / 'tables/s2.tex').write_text('\n'.join(lines) + '\n')
    return outputs


if __name__ == '__main__':
    fk.style()
    (HERE / 'figures').mkdir(exist_ok=True)
    (HERE / 'tables').mkdir(exist_ok=True)
    geometry()
    inputs = [GEOMETRY, CAL, SIM]
    outputs = historical_calibration() + historical_s2()
    outputs += [HERE / 'tables' / p for p in ('geometry.tex', 'calibration.tex', 's2.tex')]
    hashes = lambda paths: {str(p.relative_to(HERE.parent)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    (HERE / 'figure_manifest.json').write_text(json.dumps({'inputs': hashes(inputs), 'outputs': hashes(outputs),
        'generator_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'numpy': np.__version__, 'matplotlib': matplotlib.__version__,
        'historical_notice': 'The archived LDAK binary comparison is excluded. Historical panels do not validate the current package.'}, indent=2) + '\n')
    print('Rebuilt two figures and three tables; input/output hashes saved.')
