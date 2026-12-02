"""Choose source weights for the pooled direction by leave-one-cell-line-out transfer.

Truths with exchangeable split halves (the T-cell atlases' halves are donor groups, not
replicates, so they are sources only). For every truth, sources from its own cell line are
excluded, the rest are fused with candidate weights, and the panel-level cosine C (the mse
readout) and pds are measured in the scorer's pooled space. The objective is the mean C over
truths; pds is reported so no candidate is chosen that buys C with discrimination.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import itertools
import json

import numpy as np
import pandas as pd

from vcc26.pooled_fusion import TS, agreement, fuse, load_source

DATA = DATA_ROOT
CELL_LINE = {'viperturb_k562': 'K562', 'replogle_k562_gwps': 'K562', 'orion_hct116': 'HCT116',
             'orion_hek293t': 'HEK293T', 'kolf2026': 'iPSC', 'tcell_rest': 'T', 'tcell_stim8hr': 'T',
             'tcell_stim48hr': 'T'}
GROUPS = {'k562': ['replogle_k562_gwps'], 'vip': ['viperturb_k562'], 'hct': ['orion_hct116'],
          'hek': ['orion_hek293t'], 'kolf': ['kolf2026'], 'tcell': ['tcell_rest', 'tcell_stim8hr', 'tcell_stim48hr']}


def pds_score(pred, truth):
    pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    tn = truth / np.maximum(np.linalg.norm(truth, axis=1, keepdims=True), 1e-12)
    sim = pn @ tn.T
    diag = np.diag(sim)[:, None]
    rank = (sim > diag).sum(axis=1) + ((sim == diag).sum(axis=1) - 1) / 2.0
    return float(np.mean(1.0 - rank / (len(pred) - 1)))


def evaluate(src, truth, weights, panel, genes, panel_cols, gamma):
    T = src[truth]
    allowed = [n for n in src if CELL_LINE[n] != CELL_LINE[truth] and weights.get(n, 0) > 0]
    if not allowed:
        return None
    fused, den = fuse([src[n] for n in allowed], weights, len(panel), len(genes))
    keep = T.measured & ~panel_cols
    rows = T.rows
    covered = den[rows][:, keep].sum(axis=1) > 0
    base = np.log1p(TS * T.control[keep])
    pred = np.maximum(base[None, :] + fused[rows][:, keep], 0.0) - base[None, :]
    ta, tb = T.da[:, keep].astype(np.float64), T.db[:, keep].astype(np.float64)
    m = covered
    pred, ta, tb = pred[m], ta[m], tb[m]
    tt = 0.5 * (ta + tb)
    e_true = float(np.einsum('ij,ij->', ta, tb))

    def C(amp):
        p = pred * amp[:, None]
        return float(np.einsum('ij,ij->', p, tt)) / np.sqrt(max(float(np.einsum('ij,ij->', p, p)), 1e-30) * max(e_true, 1e-30))

    out = {'n': int(m.sum()), 'C': C(np.ones(len(pred))), 'pds': pds_score(pred, 0.5 * (ta + tb))}
    if gamma:
        A = np.nan_to_num(agreement([src[n] for n in allowed], len(panel))[rows][m], nan=0.0)
        norms = np.maximum(np.linalg.norm(pred, axis=1), 1e-12)
        out['C_alloc'] = C(np.clip(A, 0, None) ** gamma / norms * np.median(norms))
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--truths', default='viperturb_k562,orion_hek293t,orion_hct116,kolf2026')
    p.add_argument('--center', type=int, default=1)
    p.add_argument('--prior', type=float, default=1e5)
    p.add_argument('--out', type=Path, default=DATA / 'campaign/20261002/pooled_weight_search.json')
    a = p.parse_args()
    panel = pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str).to_numpy()
    genes = pd.read_csv(DATA / 'challenge2026/gene_names.csv').iloc[:, 0].astype(str).to_numpy()
    panel_cols = np.isin(genes, panel)
    names = sorted(CELL_LINE)
    src = {n: load_source(n, panel, genes, prior=a.prior, center=bool(a.center)) for n in names}
    grid = {'k562': [0, 1, 2], 'vip': [0, 1], 'hct': [0, 1, 2], 'hek': [0, 1, 2], 'kolf': [0, 0.5], 'tcell': [0, 0.33, 1]}
    keys = list(grid)
    results = []
    for combo in itertools.product(*[grid[k] for k in keys]):
        gw = dict(zip(keys, combo))
        if sum(v > 0 for v in gw.values()) < 2:
            continue
        weights = {n: gw[g] for g, ns in GROUPS.items() for n in ns}
        per = {t: evaluate(src, t, weights, panel, genes, panel_cols, gamma=0) for t in a.truths.split(',')}
        if any(v is None for v in per.values()):
            continue
        rec = {'weights': gw, 'C_mean': float(np.mean([v['C'] for v in per.values()])),
               'pds_mean': float(np.mean([v['pds'] for v in per.values()])),
               'per': per}
        results.append(rec)
    results.sort(key=lambda r: -r['C_mean'])
    for r in results[:15]:
        print(f"C {r['C_mean']:.4f} pds {r['pds_mean']:.4f} {r['weights']} "
              + ' '.join(f"{t[:6]}:{v['C']:.3f}/{v['pds']:.3f}" for t, v in r['per'].items()), flush=True)
    best = results[0]
    weights = {n: best['weights'][g] for g, ns in GROUPS.items() for n in ns}
    for gamma in (0.5, 1.0, 2.0):
        per = {t: evaluate(src, t, weights, panel, genes, panel_cols, gamma=gamma) for t in a.truths.split(',')}
        print(f'best weights, agreement allocation gamma {gamma}: '
              + ' '.join(f"{t[:6]}:{v['C']:.3f}->{v['C_alloc']:.3f}" for t, v in per.items()), flush=True)
    a.out.write_text(json.dumps(results, indent=1))


if __name__ == '__main__':
    main()
