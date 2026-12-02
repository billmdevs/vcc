"""Is a cell context's PERTURBATION RESPONSE DEPTH predictable from its control cells alone?

cqawesome's only public hint about getting past 0.29 is "multiple calibration and probing of the
cell line perturbation response depth ... whether they are a strong responder or weak responder".
Our pipeline calibrates every context to the same B/claim = 0.92. That target adapts to each
context's NOISE -- the cap is the mean jackknife of 40 random 400-cell control groups from that
context -- but nothing in it adapts to how strongly the context actually responds. If A, B and C
respond at different depths, one shared constant is wrong for at least two of them, and the board
has shown mse is sharply sensitive to amplitude (alpha-eq 0.31 scored 0.2036, 0.378 scored 0.1732).

The per-target version of this idea is already refuted: an ORACLE per-target amplitude is worth
only +0.0038 overall. This is the per-CONTEXT version, which is a different quantity and far
better conditioned -- one number per context instead of 300.

To be usable it must be a RULE computable from control cells, because D/E/F ship nothing else.
So: measure each screen's true response depth, measure candidate statistics of its control cells,
and ask leave-one-context-out whether any statistic predicts the depth.

Response depth is the mean split-half-disattenuated energy <dA, dB> of a context's responses,
over a COMMON gene set -- a screen measuring 18,106 genes would otherwise look deeper than one
measuring 7,679 for purely technical reasons.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import numpy as np
import scipy.sparse as sp

from vcc26 import challenge
from vcc26.atlas import ATLAS
from xcontext_gate import Corpus
from xcontext_program_activity import control_cells
from xcontext_rank_ceiling import responsive


def control_stats(screen, genes):
    """Statistics of a context's control population, all computable for A/B/C and D/E/F."""
    y = control_cells(screen, genes)          # cells x genes, CP-5e4 then log1p, mean-centred
    if y is None or y.shape[0] < 500:
        return None
    z = np.load(ATLAS / screen / 'controls.npz')
    x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))[:, genes]
    tot = np.asarray(x.sum(axis=1)).ravel()
    tot = tot[tot > 0]
    cpm = np.asarray(x.sum(axis=0)).ravel() * 1e6 / max(float(x.sum()), 1.0)

    per_gene_var = y.var(axis=0)
    total_var = float(per_gene_var.sum())
    # how concentrated the population's variation is: a context whose cells vary along few axes
    # has fewer directions a perturbation can push it along
    k = min(50, y.shape[0] - 1, y.shape[1] - 1)
    from xcontext_rank_ceiling import randomized_rsv
    v = randomized_rsv(y, k)
    top = ((y @ v.T) ** 2).sum(axis=0)
    return {
        'median_umi': float(np.median(tot)),
        'genes_over_5cpm': float((cpm > 5).sum()),
        'total_variance': total_var,
        'mean_gene_variance': float(per_gene_var.mean()),
        'frac_var_top10': float(top[:10].sum() / max(total_var * y.shape[0], 1e-9)),
        'frac_var_top50': float(top[:k].sum() / max(total_var * y.shape[0], 1e-9)),
        'expr_entropy': float(-(lambda p: (p * np.log(np.maximum(p, 1e-12))).sum())(cpm / cpm.sum())),
        'cell_cv': float(np.std(tot) / max(np.mean(tot), 1e-9)),
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--n-eval', type=int, default=300)
    p.add_argument('--out', type=Path,
                   default=DATA_ROOT / 'campaign/20261011/context_response_depth.json')
    a = p.parse_args()
    c = Corpus(a.corpus)
    axis = challenge.axis()

    # common gene set: measured by every screen that has control cells
    hosts = [s for s in c.screens if (ATLAS / s / 'controls.npz').exists()]
    common = np.ones(len(axis), dtype=bool)
    for s in hosts:
        common &= c.mask(s)
    genes = np.flatnonzero(common)
    print(f'{len(hosts)} contexts with control cells, {len(genes)} genes measured by all of them\n',
          flush=True)

    rows = []
    for s in hosts:
        tg = responsive(c, s, genes, a.n_eval)
        if len(tg) < 50:
            continue
        A, B = c.halves(s, tg, genes)
        energy = float(np.einsum('ij,ij->i', A, B).mean())
        st = control_stats(s, genes)
        if st is None:
            continue
        rec = {'screen': s, 'family': c.screens[s]['family'], 'depth': energy, **st}
        rows.append(rec)
        print(f'{s:26s} depth {energy:9.3f}  umi {st["median_umi"]:8.0f}  '
              f'var {st["total_variance"]:8.1f}  top10 {st["frac_var_top10"]:.3f}', flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    feats = [k for k in df.columns if k not in ('screen', 'family', 'depth')]
    y = np.log(df.depth.to_numpy())            # depth spans ~7x; predict it in log space

    print(f'\n=== can any single control statistic predict response depth? (n={len(df)}) ===')
    print(f'{"statistic":>20s} {"pearson(log)":>13s} {"spearman":>9s} {"LOO r":>8s}')
    from scipy.stats import pearsonr, spearmanr
    out = {}
    for f in feats:
        x = df[f].to_numpy(dtype=float)
        if np.std(x) < 1e-12:
            continue
        lx = np.log(np.maximum(x, 1e-12)) if (x > 0).all() else x
        r = pearsonr(lx, y).statistic
        rho = spearmanr(x, y).statistic
        # leave-one-out: fit the 1-D line without each context, predict it, correlate
        pred = []
        for i in range(len(df)):
            m = np.ones(len(df), bool); m[i] = False
            b1, b0 = np.polyfit(lx[m], y[m], 1)
            pred.append(b1 * lx[i] + b0)
        loo = pearsonr(np.array(pred), y).statistic
        out[f] = {'pearson_log': float(r), 'spearman': float(rho), 'loo_r': float(loo)}
        print(f'{f:>20s} {r:13.3f} {rho:9.3f} {loo:8.3f}')

    a.out.write_text(json.dumps({'contexts': rows, 'predictors': out}, indent=1))
    print(f'\ndepth range: {df.depth.min():.2f} .. {df.depth.max():.2f} '
          f'({df.depth.max() / max(df.depth.min(), 1e-9):.1f}x across contexts)')
    print('wrote', a.out)


if __name__ == '__main__':
    main()
