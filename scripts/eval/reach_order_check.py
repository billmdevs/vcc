"""Does the significance of our emitted cells follow our confidence? (reach diagnosis, 10-20)

Raw reach (cell_eval2 `metrics/direction.py`) walks the reference's DE genes in OUR order: significant first, then
ascending p-value of our 400 cells against the held-out controls (gpudge Mann-Whitney, p = erfc(z / sqrt 2) in
float64), and stops at the deepest prefix that is still 90% sign-correct. This script computes that order for a sample
of targets with the scorer's own `compute_de` (released controls standing in for the held-out ones) and compares it
with the confidence order the build intended: calls chosen by |call_lfc| x CPM^alpha, ordered by the call priority,
then mapped to tilt magnitude by the emitter's `grade` (see `build_from_effects.build_context`).

    python scripts/eval/reach_order_check.py <prediction.h5ad> --cell-dir <dir> --priority-dir <dir> [--context A]
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
from scipy import stats

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from build_from_effects import load_effects  # noqa: E402
from vcc26 import challenge  # noqa: E402

CHALLENGE = DATA_ROOT / 'challenge2026'


def confidence_order(call_row, cpm, tested, calls, cpm_alpha, priority_row):
    """Called gene indices, most confident first -- exactly the order `build_context` hands to `grade`."""
    ranked = np.where(tested, np.abs(call_row), 0.0)
    if cpm_alpha > 0:
        ranked = ranked * cpm ** cpm_alpha
    top = np.argpartition(-ranked, min(calls, ranked.size - 1))[:calls]
    top = top[ranked[top] > 0]
    if priority_row is None:
        return top[np.argsort(-ranked[top], kind='stable')]
    key = np.lexsort((-ranked[top], -priority_row[top]))
    return top[key]


def scorer_order(df):
    """The reach ranking key on OUR table: significant first, p_adj, p_value, |lfc| desc."""
    return df.sort(['sig', 'p_adj', 'p_value', 'abs_lfc'], descending=[True, False, False, True])


def main():
    p = argparse.ArgumentParser()
    p.add_argument('prediction', type=Path)
    p.add_argument('--cell-dir', type=Path, required=True)
    p.add_argument('--priority-dir', type=Path, default=None)
    p.add_argument('--context', default='A')
    p.add_argument('--targets', type=int, default=40)
    p.add_argument('--calls', type=int, default=4000)
    p.add_argument('--cpm-alpha', type=float, default=0.35)
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    from cell_eval2.de_compute import compute_de

    ctx = a.context
    panel = list(challenge.panel())
    genes = challenge.axis().astype(str)
    backed = ad.read_h5ad(a.prediction, backed='r')
    try:
        obs = backed.obs
        in_ctx = obs['context'].astype(str) == ctx
        names = sorted(set(obs.loc[in_ctx, 'target_gene'].astype(str)))
        sample = sorted(np.random.default_rng(a.seed).choice(names, size=min(a.targets, len(names)), replace=False))
        rows = np.flatnonzero(in_ctx.to_numpy() & obs['target_gene'].astype(str).isin(sample).to_numpy())
        pred = backed[rows].to_memory()
    finally:
        backed.file.close()
    ctrl = ad.read_h5ad(CHALLENGE / f'context_{ctx}.h5ad')
    ctrl.obs['target_gene'] = 'non-targeting'
    comb = ad.concat([pred, ctrl], join='outer')
    comb.obs['target_gene'] = pd.Categorical(comb.obs['target_gene'].astype(str))
    de = compute_de(comb, backend='auto', groupby='target_gene', reference='non-targeting', mean_calc='arithmetic',
                    epsilon=1e-9, input_type='counts', target_sum=1e6, clip_value=None,
                    filter_gene_min_cpm_cell=5.0, fdr_scope='per_pert', device='cuda')
    gcol = 'feature' if 'feature' in de.columns else 'gene'
    de = de.rename({gcol: 'feature'}).filter(pl.col('target') != pl.col('feature'))
    de = de.with_columns(sig=pl.col('p_adj') < 0.05, abs_lfc=pl.col('log2_fold_change').abs())

    counts = challenge.controls(ctx)
    lib = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1)
    cpm = np.asarray(counts.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
    nz = np.asarray((counts > 0).mean(axis=0)).ravel()
    tested = cpm > 5.0
    cell = a.cell_dir / f'{ctx}.npz'
    with np.load(cell) as f:
        key = 'call_lfc' if 'call_lfc' in f.files else 'lfc'
    call = load_effects(cell, panel, genes, key=key)
    prio = load_effects(a.priority_dir / f'{ctx}.npz', panel, genes, key='priority') if a.priority_dir else None
    gidx = {g: i for i, g in enumerate(genes)}

    per = []
    for t in sample:
        i = panel.index(t)
        order = confidence_order(call[i], cpm, tested, a.calls, a.cpm_alpha, None if prio is None else prio[i])
        pos = np.full(len(genes), -1)
        pos[order] = np.arange(order.size)
        d = de.filter(pl.col('target') == t)
        g = np.array([gidx.get(x, -1) for x in d['feature'].to_list()])
        keep = g >= 0
        d, g = d.filter(pl.Series(keep)), g[keep]
        pv = np.clip(d['p_value'].to_numpy().astype(np.float64), 1e-320, 1.0)
        z = stats.norm.isf(pv / 2.0)
        called = pos[g] >= 0
        rho_conf = stats.spearmanr(-pos[g][called], z[called]).statistic if called.sum() > 10 else np.nan
        rho_cpm = stats.spearmanr(cpm[g][called], z[called]).statistic if called.sum() > 10 else np.nan
        rho_nz = stats.spearmanr(nz[g][called], z[called]).statistic if called.sum() > 10 else np.nan
        ranked = scorer_order(d.with_columns(pl.Series('gi', g), pl.Series('z', z)))
        top50 = ranked.head(50)
        tg = top50['gi'].to_numpy()
        tpos = pos[tg]
        conf50 = order[:50]
        per.append({
            'target': t, 'n_called': int(order.size), 'n_tested_in_de': int(len(g)),
            'n_sig': int(d['sig'].sum()), 'sig_uncalled': int((d['sig'].to_numpy() & ~called).sum()),
            'rho_conf_z': float(rho_conf), 'rho_cpm_z': float(rho_cpm), 'rho_nonzero_z': float(rho_nz),
            'top50_sig_called_frac': float((tpos >= 0).mean()),
            'top50_sig_in_conf_top200': float(((tpos >= 0) & (tpos < 200)).mean()),
            'top50_sig_in_conf_top500': float(((tpos >= 0) & (tpos < 500)).mean()),
            'top50_sig_median_conf_pos': float(np.median(tpos[tpos >= 0])) if (tpos >= 0).any() else None,
            'top50_sig_median_cpm': float(np.median(cpm[tg])),
            'conf50_median_cpm': float(np.median(cpm[conf50])),
            'conf50_median_z': float(np.median(z[np.isin(g, conf50)])) if np.isin(g, conf50).any() else None,
            'conf_last1000_median_z': float(np.median(z[np.isin(g, order[-1000:])])) if np.isin(g, order[-1000:]).any() else None,
        })
        r = per[-1]
        print(f"{t:12s} called {r['n_called']} sig {r['n_sig']} (uncalled {r['sig_uncalled']})  "
              f"rho(conf,|z|) {r['rho_conf_z']:+.2f}  rho(cpm,|z|) {r['rho_cpm_z']:+.2f}  "
              f"rho(nonzero,|z|) {r['rho_nonzero_z']:+.2f}  top50-by-p in conf top500 {r['top50_sig_in_conf_top500']:.2f}  "
              f"z conf-top50 {r['conf50_median_z']} vs conf-last1000 {r['conf_last1000_median_z']}", flush=True)
    keys = ['rho_conf_z', 'rho_cpm_z', 'rho_nonzero_z', 'top50_sig_called_frac', 'top50_sig_in_conf_top200',
            'top50_sig_in_conf_top500', 'top50_sig_median_conf_pos', 'top50_sig_median_cpm', 'conf50_median_cpm',
            'conf50_median_z', 'conf_last1000_median_z', 'n_sig', 'sig_uncalled']
    summary = {k: float(np.nanmedian([np.nan if r[k] is None else r[k] for r in per])) for k in keys}
    print('\nMEDIAN over targets:', json.dumps({k: round(v, 3) for k, v in summary.items()}), flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps({'prediction': str(a.prediction), 'context': ctx, 'summary': summary,
                                 'targets': per}, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
