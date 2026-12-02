"""Does a built prediction REALISE what its inputs intended? (item 3 of Bill's 11-02 program)

Reads the emitted cells of one context from a built prediction.h5ad and compares them with the inputs the build
was given (`prediction.build.json` -> inputs.<ctx>.cell / bulk / priority):

  per-cell (DE) channel -- the official DE table (cell_eval2 `compute_de`, the scorer's settings: counts, 1e6
  per-cell normalisation, arithmetic means, CPM > 5 control-side filter, per-pert BH) of our cells against the
  RELEASED controls (a proxy for the held-out ones, same experiment):
    * of the genes the head gives a non-zero per-cell lfc: share realised significant, share realised with the
      intended sign (all, and among the significant), Spearman of intended priority vs realised -log10 p
      (reach walks OUR adj-p / p order, so this is the confidence order the scorer actually sees), and the
      realised-vs-intended log2 fold change (nmae reads the realised lfc);
    * significant genes the head did NOT intend (generation artefacts);
  pooled channel -- realised pseudobulk log2 ratio (sum counts -> 5e4 -> log1p, as the scorer builds it) vs the
    intended bulk lfc: cosine on non-panel genes (pds ignores all panel genes) and the norm ratio.

Read-only. Nothing here changes a package.
    audit_realization.py <prediction.h5ad> <build.json> <ctx> <out.json> [--targets N] [--seed S]
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp
from scipy.stats import spearmanr

TS = 5e4


def pseudobulk_log(X):
    s = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    return np.log1p(s / max(s.sum(), 1.0) * TS)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('pred', type=Path)
    ap.add_argument('build', type=Path)
    ap.add_argument('ctx')
    ap.add_argument('out', type=Path)
    ap.add_argument('--targets', type=int, default=60)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--challenge', type=Path,
                    default=Path(os.environ.get('VCC_CHALLENGE_DIR', str(DATA_ROOT / 'challenge2026_final'))))
    a = ap.parse_args()

    from cell_eval2.de_compute import compute_de

    build = json.loads(a.build.read_text())
    inp = build['inputs'][a.ctx]
    cell = np.load(inp['cell']['path'])
    bulk = np.load(inp['bulk']['path'])
    prio = np.load(inp['priority']['path'])
    genes = cell['genes'].astype(str)
    assert (bulk['genes'].astype(str) == genes).all() and (prio['genes'].astype(str) == genes).all()
    tlist = cell['targets'].astype(str)
    panel = set(tlist)

    backed = ad.read_h5ad(a.pred, backed='r')
    try:
        obs = backed.obs
        in_ctx = (obs['context'].astype(str) == a.ctx).to_numpy()
        targets = sorted(set(obs.loc[in_ctx, 'target_gene'].astype(str)))
        assert set(targets) == panel, 'prediction and head disagree on the panel'
        rng = np.random.default_rng(a.seed)
        pick = sorted(rng.choice(targets, size=min(a.targets, len(targets)), replace=False))
        rows = np.flatnonzero(in_ctx & obs['target_gene'].astype(str).isin(pick).to_numpy())
        pred = backed[rows].to_memory()
    finally:
        backed.file.close()
    assert list(pred.var_names.astype(str)) == list(genes), 'gene axis differs from the head'
    pred.X = sp.csr_matrix(pred.X)

    ctrl = ad.read_h5ad(a.challenge / f'context_{a.ctx}.h5ad')
    assert list(ctrl.var_names.astype(str)) == list(genes)
    ctrl.X = sp.csr_matrix(ctrl.X)
    ctrl_bulk = pseudobulk_log(ctrl.X)

    # official DE of our cells vs the released controls
    ctrl.obs = pd.DataFrame({'target_gene': 'non-targeting'}, index=ctrl.obs_names.astype(str) + '_ctrl')
    pred.obs = pd.DataFrame({'target_gene': pred.obs['target_gene'].astype(str).to_numpy()},
                            index=pred.obs_names.astype(str))
    comb = ad.concat([pred, ctrl], join='outer')
    comb.obs['target_gene'] = pd.Categorical(comb.obs['target_gene'].astype(str))
    de = compute_de(comb, backend='auto', groupby='target_gene', reference='non-targeting',
                    mean_calc='arithmetic', epsilon=1e-9, input_type='counts', target_sum=1e6,
                    clip_value=None, filter_gene_min_cpm_cell=5.0, fdr_scope='per_pert', device='cuda')
    gcol = 'feature' if 'feature' in de.columns else 'gene'
    de = de.filter(pl.col('target') != pl.col(gcol))
    lcol = [c for c in de.columns if 'fold' in c.lower() or c.lower() in ('lfc', 'log2fc', 'logfc')][0]
    gi = {g: i for i, g in enumerate(genes)}
    ti = {t: i for i, t in enumerate(tlist)}
    panel_mask = np.isin(genes, list(panel))

    per = []
    pooled = []
    for t in pick:
        d = de.filter(pl.col('target') == t)
        gidx = np.array([gi[g] for g in d[gcol].to_list()])
        p = d['p_value'].to_numpy() if 'p_value' in d.columns else d['pval'].to_numpy()
        q = d['p_adj'].to_numpy()
        rl = d[lcol].to_numpy()
        r = ti[t]
        il = cell['lfc'][r][gidx]
        ip = prio['priority'][r][gidx]
        intended = il != 0
        sig = q < 0.05
        fin = np.isfinite(rl)
        m = intended & fin
        sign_ok = np.sign(rl[m]) == np.sign(il[m])
        sig_m = sig[m]
        rho = spearmanr(ip[m], -np.log10(np.clip(p[m], 1e-300, 1)))[0] if m.sum() > 10 else np.nan
        top = np.argsort(-ip[m])[:100]
        realised_top = np.argsort(p[m], kind='stable')[:100]
        overlap_top100 = len(set(top) & set(realised_top)) / max(len(top), 1)
        # realised vs intended log2 fold change among realised-significant intended genes
        mm = sig_m & np.isfinite(rl[m])
        slope = float(np.median(np.abs(rl[m][mm]) / np.maximum(np.abs(il[m][mm]), 1e-9))) if mm.sum() > 5 else np.nan
        pear = float(np.corrcoef(rl[m], il[m])[0, 1]) if m.sum() > 10 else np.nan
        per.append(dict(target=t, tested=int(len(gidx)), intended=int(m.sum()), n_sig=int(sig.sum()),
                        sig_intended=float(sig_m.mean()) if m.any() else np.nan,
                        sign_ok_all=float(sign_ok.mean()) if m.any() else np.nan,
                        sign_ok_sig=float(sign_ok[sig_m].mean()) if sig_m.any() else np.nan,
                        spurious_sig=int((sig & ~intended).sum()),
                        rho_priority_p=float(rho), top100_overlap=overlap_top100,
                        lfc_pearson=pear, lfc_median_ratio_sig=slope))
        # pooled channel
        rows_t = np.flatnonzero(pred.obs['target_gene'].astype(str).to_numpy() == t)
        b = pseudobulk_log(pred.X[rows_t])
        real = b - ctrl_bulk                         # the scorer's delta: log1p(TS share) minus control's
        # intended delta in the SAME space: control shares tilted by 2**(alpha * bulk lfc), renormalised (the carriers'
        # target), then log1p(TS q) minus the control's log1p(TS p)
        alpha = float(build['contexts'][a.ctx]['alpha'])
        p0 = np.expm1(ctrl_bulk) / TS
        q = p0 * np.exp2(np.clip(np.nan_to_num(alpha * bulk['lfc'][r]), -8, 8))
        q = q / max(q.sum(), 1e-30)
        want = np.log1p(TS * q) - ctrl_bulk
        keep = ~panel_mask & np.isfinite(want)
        x, y = real[keep], want[keep]
        cos = float(x @ y / (np.linalg.norm(x) * np.linalg.norm(y) + 1e-30))
        pooled.append(dict(target=t, cos_nonpanel=cos, norm_ratio=float(np.linalg.norm(x) / (np.linalg.norm(y) + 1e-30)),
                           intended_norm=float(np.linalg.norm(y))))

    P = pd.DataFrame(per)
    Q = pd.DataFrame(pooled)
    summ = {'ctx': a.ctx, 'targets': len(pick), 'pred': str(a.pred),
            'per_cell': {k: float(np.nanmedian(P[k])) for k in P.columns if k != 'target'},
            'per_cell_mean': {k: float(np.nanmean(P[k])) for k in P.columns if k != 'target'},
            'pooled': {k: float(np.nanmedian(Q[k])) for k in Q.columns if k != 'target'},
            'worst_sign_ok_sig': P.nsmallest(5, 'sign_ok_sig')[['target', 'sign_ok_sig', 'n_sig']].to_dict('records'),
            'worst_rho': P.nsmallest(5, 'rho_priority_p')[['target', 'rho_priority_p']].to_dict('records'),
            'worst_pooled_cos': Q.nsmallest(5, 'cos_nonpanel')[['target', 'cos_nonpanel', 'intended_norm']].to_dict('records')}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps({'summary': summ, 'per_target': per, 'pooled': pooled}, indent=1, default=float))
    print(json.dumps(summ, indent=1, default=float))


if __name__ == '__main__':
    main()
