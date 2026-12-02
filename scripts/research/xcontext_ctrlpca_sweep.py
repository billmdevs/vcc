"""Track B, step 3: how hard should the pooled prediction be projected onto the destination's
own control-cell variation span?

`xcontext_rank_ceiling.py` found that a context's control PCs contain 0.60 of its true response
energy at K=64 and 0.63 at K=256 -- more than the span of every other screen's responses put
together. Our prediction's component outside that span is therefore mostly error, and projecting
should buy mse. It should also cost pds, because projecting many targets onto one shared span
makes them more alike and pds is a discrimination score. This measures the trade.

Production today smooths only the strongest 10-20% of targets at k=100, retain 0.3. The arms
here sweep k, the retained orthogonal fraction, and the share of targets smoothed.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse

import numpy as np

from vcc26 import challenge
from xcontext_gate import ANCH_MSE, ANCH_PDS, Corpus, fuse, mse_raw, pds_of
from xcontext_rank_ceiling import control_pcs, responsive


def smooth(pred, P, retain, fraction):
    """Pull the `fraction` largest-norm rows toward span(P), keeping `retain` of the rest."""
    out = pred.copy()
    n = len(pred)
    norms = np.linalg.norm(pred, axis=1)
    pick = np.argsort(-norms)[:max(1, int(round(fraction * n)))]
    X = pred[pick]
    proj = (X @ P.T) @ P
    new = proj + retain * (X - proj)
    # keep each row's norm, so this is a direction change only and amplitude stays calibrated
    s = np.linalg.norm(X, axis=1) / np.maximum(np.linalg.norm(new, axis=1), 1e-12)
    out[pick] = new * s[:, None]
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--n-eval', type=int, default=300)
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()
    c = Corpus(a.corpus)
    panel = set(challenge.panel())
    arms = [('none', 0, 0.0, 0.0)]
    for k in (32, 64, 128, 256):
        for retain in (0.2, 0.3, 0.5):
            for frac in (0.2, 1.0):
                arms.append((f'k{k}_r{retain}_f{frac}', k, retain, frac))

    rows = []
    for dest in c.screens:
        genes = np.flatnonzero(c.mask(dest))
        P = control_pcs(dest, genes, 256)
        if P is None:
            print(f'{dest:26s} no control cells, skipped', flush=True)
            continue
        tg = responsive(c, dest, genes, a.n_eval)
        if len(tg) < 50:
            continue
        A, B = c.halves(dest, tg, genes)
        e = np.einsum('ij,ij->i', A, B)
        pred, cov, _ = fuse(c, dest, tg, genes, weights=None, center=True)
        ok = (e > 0) & cov
        names = challenge.axis()[genes]
        feat = np.array([i for i, g in enumerate(names) if g not in panel])
        best = None
        for label, k, retain, frac in arms:
            q = pred if k == 0 else smooth(pred, P[:k], retain, frac)
            m = mse_raw(q[ok], A[ok], B[ok])
            d = pds_of(q[ok][:, feat], A[ok][:, feat], B[ok][:, feat])
            ms = (ANCH_MSE[0] - m) / (ANCH_MSE[0] - ANCH_MSE[1])
            ds = (d - ANCH_PDS[0]) / (ANCH_PDS[1] - ANCH_PDS[0])
            rows.append({'dest': dest, 'arm': label, 'mse_raw': m, 'pds_raw': d,
                         'mse_scaled': ms, 'pds_scaled': ds, 'sum_scaled': ms + ds})
            if label == 'none':
                best = rows[-1]
        print(f'{dest:26s} base mse {best["mse_raw"]:.4f} pds {best["pds_raw"]:.4f}', flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    agg = df.groupby('arm')[['mse_raw', 'pds_raw', 'mse_scaled', 'pds_scaled', 'sum_scaled']].mean()
    agg = agg.sort_values('sum_scaled', ascending=False)
    print('\n=== mean over held-out contexts, best scaled sum first ===')
    print(agg.round(4).to_string())
    base = agg.loc['none']
    print(f'\nbaseline (no smoothing): mse_scaled {base.mse_scaled:+.4f} pds_scaled '
          f'{base.pds_scaled:+.4f} sum {base.sum_scaled:+.4f}')
    top = agg.index[0]
    w = df[df.arm == top].set_index('dest').sum_scaled > df[df.arm == 'none'].set_index('dest').sum_scaled
    print(f'best arm {top} beats no-smoothing in {int(w.sum())}/{len(w)} contexts')
    out = a.out or (a.corpus / 'ctrlpca_sweep.csv')
    df.to_csv(out, index=False)
    print('wrote', out)


if __name__ == '__main__':
    main()
