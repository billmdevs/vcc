"""DC3 measurement (10-22): is DC2 calibrated on the LG1 + VM1m heads?

DC2's label is `sign(final head) == sign(real lfc)` over a destination's reference-DE entries, so its isotonic P2 is
directly comparable with the measured sign accuracy of the final head on the fixture's reference-DE genes. For each
fixture and head variant: entries = reference-significant (p_adj < 0.05) pairs on the fixture's genes where the head is
live and the gene is tested (control CPM > 5); measured accuracy vs DC2's mean P2 on the same entries (plain mean and
the per-target mean that DC2's 1 / n_conf training weights correspond to).

    python scripts/eval/dc3_calibration_check.py
"""
from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import polars as pl

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import de_calibration_experiment as dc  # noqa: E402

OUT = dc.OUT
VARIANTS = {'HEPG2': [('baseline', ''), ('LG1', '_lga'), ('LG1 + VM1m', '_lgavmm')],
            'JURKAT': [('baseline', ''), ('LG1', '_lgb'), ('LG1 + VM1m', '_lgbvmm')],
            'JURKAT32': [('baseline', ''), ('LG1', '_lgb'), ('LG1 + VM1m', '_lgbvmm')],
            'H1': [('baseline', ''), ('VM1m', '_vm1m')]}


def reference(ctx):
    cache = OUT / f'scorer_{ctx}' / 'real_cache'
    path = sorted(cache.glob('de_wilcoxon_table-*.parquet'))[0]
    t = pl.read_parquet(path)
    gene = 'feature' if 'feature' in t.columns else 'gene'
    padj = next(c for c in ('p_adj', 'fdr', 'padj', 'p_value_adj') if c in t.columns)
    t = t.filter((pl.col(padj) < 0.05) & (pl.col('target') != pl.col(gene)))
    return t.select(pl.col('target'), pl.col(gene).alias('gene'), pl.col('log2_fold_change').alias('lfc'))


def main():
    rows = []
    for ctx, variants in VARIANTS.items():
        targets, genes, counts = dc.fixture(ctx)
        cpm = dc.cpm_of(counts)
        tested = cpm > 5.0
        ref = reference(ctx)
        tix = {t: i for i, t in enumerate(targets)}
        gix = {g: i for i, g in enumerate(genes)}
        ref = ref.filter(pl.col('target').is_in(list(tix)) & pl.col('gene').is_in(list(gix)))
        rt = np.array([tix[t] for t in ref['target'].to_list()])
        rg = np.array([gix[g] for g in ref['gene'].to_list()])
        lr = ref['lfc'].to_numpy()
        for name, sfx in variants:
            h = np.load(OUT / ctx / f'heads{sfx}.npz')
            d = np.load(OUT / ctx / f'heads{sfx}_dc2.npz')
            sign = np.sign(h['call_lfc'].astype(np.float64))
            live = h['c'] != 0
            ok = live[rt, rg] & tested[rg] & (sign[rt, rg] != 0) & (lr != 0)
            hit = (sign[rt, rg] == np.sign(lr))[ok]
            p2 = d['P2'][rt, rg][ok].astype(np.float64)
            tt = rt[ok]
            per_t_acc = np.mean([hit[tt == i].mean() for i in np.unique(tt)])
            per_t_p2 = np.mean([p2[tt == i].mean() for i in np.unique(tt)])
            rows.append({'ctx': ctx, 'head': name, 'entries': int(ok.sum()), 'acc': float(hit.mean()),
                         'mean_P2': float(p2.mean()), 'acc_per_target': float(per_t_acc), 'P2_per_target': float(per_t_p2)})
            r = rows[-1]
            print(f"{ctx:9s} {name:11s} entries {r['entries']:6d}  accuracy {r['acc']:.4f}  mean P2 {r['mean_P2']:.4f}  "
                  f"gap {r['acc'] - r['mean_P2']:+.4f} | per target: accuracy {r['acc_per_target']:.4f}  P2 "
                  f"{r['P2_per_target']:.4f}  gap {r['acc_per_target'] - r['P2_per_target']:+.4f}", flush=True)
    print('\nchange from the baseline head (accuracy vs DC2 mean P2):')
    for ctx in VARIANTS:
        b = next(r for r in rows if r['ctx'] == ctx and r['head'] == 'baseline')
        for r in rows:
            if r['ctx'] == ctx and r['head'] != 'baseline':
                print(f"  {ctx:9s} {r['head']:11s} accuracy {r['acc'] - b['acc']:+.4f}   mean P2 {r['mean_P2'] - b['mean_P2']:+.4f}")


if __name__ == '__main__':
    main()
