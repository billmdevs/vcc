"""Replay the official DE members on a real fixture with the call set RE-RANKED, budget held fixed.

Our emitter picks each target's call set as the top-N genes by |call_lfc|, and orders them the same
way. |lfc| is expression-independent, but the reference's significant set is not: on the H1 fixture
a significant gene at 275 CPM moved a median |lfc| of 0.15, one at 7.6 CPM moved 0.72, and the
high-expression gene is 3.3x likelier to be significant at all. Ranking the reference's OWN true
fold changes by |lfc| recovers 36% of its significant set at depth n_real; ranking them by
|lfc| x sqrt(control CPM) recovers 78%. So the call ranking is in the wrong space for the Wilcoxon
members, whatever the model.

This holds the per-target call count N fixed at what our prediction actually called, changes only
WHICH N genes and their order, keeps our predicted signs, and recomputes fid / reach / jac with the
formulas of the vcc2026 metric document (sections 3-5). nmae reads fold-change magnitudes on the
reference gate and is unchanged by a re-ranking, so it is not replayed.
"""
from __future__ import annotations

from pathlib import Path
import argparse
import json

import numpy as np
import polars as pl

ANCHOR = {'fid': (0.51259, 0.80912), 'reach': (0.07875, 0.96620), 'jac': (0.03032, 0.40478)}


def members(sig, lref, lpred, order, n_call):
    """fid, reach, jac for one target. `order` ranks every tested gene, most confident first."""
    n_real = int(sig.sum())
    called = np.zeros(len(sig), bool)
    called[order[:n_call]] = True
    adj = np.isfinite(lref) & (lref != 0)
    match = np.sign(lpred) == np.sign(lref)

    pred_set = called & adj                              # section 3: calls that are adjudicable
    n_pred = int(pred_set.sum())
    k = int((pred_set & match).sum())
    fid = None if (n_pred == 0 and n_real == 0) else (k / max(n_pred, n_real) if max(n_pred, n_real) else 0.0)

    reach = None                                         # section 4: walk S in OUR order
    if n_real:
        rank = np.empty(len(order), int)
        rank[order] = np.arange(len(order))
        pool = np.flatnonzero(sig & adj)
        pool = pool[np.argsort(rank[pool])]
        if pool.size:
            purity = np.cumsum(match[pool]) / np.arange(1, pool.size + 1)
            ok = np.flatnonzero(purity >= 0.9)
            reach = ((ok[-1] + 1) if ok.size else 0) / n_real
        else:
            reach = 0.0

    union = int((called | sig).sum())                    # section 5
    jac = 1.0 if union == 0 else int((called & sig).sum()) / union
    return fid, reach, jac


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--real', type=Path, required=True)
    p.add_argument('--pred', type=Path, required=True)
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()

    r = pl.read_parquet(a.real).filter((pl.col('ref_mean') > 5.0) & (pl.col('target') != pl.col('feature')))
    r = r.select('target', 'feature', 'ref_mean', pl.col('log2_fold_change').alias('lref'),
                 (pl.col('p_adj') < 0.05).alias('sig'))
    q = pl.read_parquet(a.pred).select('target', 'feature', pl.col('log2_fold_change').alias('lpred'),
                                       pl.col('p_adj').alias('pa'), pl.col('p_value').alias('pv'))
    d = r.join(q, on=['target', 'feature'], how='inner')

    arms = ['current', 'lfc*sqrt(cpm)', 'lfc*cpm^0.75', 'cpm only']
    acc = {k: {'fid': [], 'reach': [], 'jac': []} for k in arms}
    for _, g in d.group_by('target'):
        sig = g['sig'].to_numpy()
        lref = g['lref'].to_numpy()
        lp = g['lpred'].to_numpy()
        C = g['ref_mean'].to_numpy()
        pa, pv = g['pa'].to_numpy(), g['pv'].to_numpy()
        n_call = int((pa < 0.05).sum())                   # what our prediction actually called
        cur = np.lexsort((-np.abs(lp), pv, pa))           # the scorer's own confidence order
        orders = {'current': cur,
                  'lfc*sqrt(cpm)': np.argsort(-np.abs(lp) * np.sqrt(C)),
                  'lfc*cpm^0.75': np.argsort(-np.abs(lp) * C ** 0.75),
                  'cpm only': np.argsort(-C)}
        for k, o in orders.items():
            f, rc, j = members(sig, lref, lp, o, n_call)
            if f is not None:
                acc[k]['fid'].append(f)
            if rc is not None:
                acc[k]['reach'].append(rc)
            acc[k]['jac'].append(j)

    out = {}
    print(f'{"arm":>16s} {"fid":>8s} {"reach":>8s} {"jac":>8s} | {"fid_sc":>7s} {"reach_sc":>8s} {"jac_sc":>7s} | {"overall d":>9s}')
    base = None
    for k in arms:
        m = {x: float(np.mean(v)) for x, v in acc[k].items()}
        sc = {x: (m[x] - ANCHOR[x][0]) / (ANCHOR[x][1] - ANCHOR[x][0]) for x in m}
        tot = sum(sc.values())
        base = tot if base is None else base
        out[k] = {'raw': m, 'scaled': sc}
        print(f'{k:>16s} {m["fid"]:8.4f} {m["reach"]:8.4f} {m["jac"]:8.4f} | {sc["fid"]:+7.4f} {sc["reach"]:+8.4f} '
              f'{sc["jac"]:+7.4f} | {(tot - base) / 6:+9.4f}')
    print('scaled with the BOARD anchors (A/B/C); overall d = change in the six-member mean vs current')
    if a.out:
        a.out.write_text(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
