"""Learn the pooled per-target amplitude from transferable features, leave-one-truth-out.

The pooled direction u_t is fixed (production blend, cis x8); pds ignores amplitude, and at a fixed
spread the panel cosine C that sets mse is maximised by a_t proportional to the expected projection
E[<u_t, d_t>]. The hand rule (fused_norm^0.5 x agreement x (1 + 2 ess)) reaches mean held-out C ~0.114;
an oracle using the realised projection reaches ~0.167. This fits E[projection | features] with a small
gradient-boosted model on three truths and scores C on the fourth.

Features (all computable for a challenge context): fused-source norm, incumbent norm, cross-source
agreement, number of covering sources, source split-half reproducibility, essentiality (own/pan),
target expression in the destination, cosine between the incumbent and fused directions.
"""
from pathlib import Path
import sys

import numpy as np

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pooled_eval import BASE_W, Truth
from vcc26.pooled_fusion import TS, agreement, fuse


def features(t: Truth, lam=0.35, boost=8.0):
    src = t.sources(True)
    fused, den = fuse(src, BASE_W, len(t.panel), len(t.axis))
    A = np.nan_to_num(agreement(src, len(t.panel))[t.T.rows], nan=0.0)
    F = np.maximum(t.base[None, :] + fused[t.T.rows], 0.0) - t.base[None, :]
    I = t.inc
    nI, nF = np.linalg.norm(I, axis=1), np.linalg.norm(F, axis=1)
    U = (1 - lam) * I / np.maximum(nI, 1e-12)[:, None] + lam * F / np.maximum(nF, 1e-12)[:, None]
    U = U / np.maximum(np.linalg.norm(U, axis=1), 1e-12)[:, None]
    m = t.cis & (U < 0)
    U[m] *= boost
    U = U / np.maximum(np.linalg.norm(U, axis=1), 1e-12)[:, None]
    # source split-half reproducibility per target, averaged over covering sources
    rep = np.zeros(len(t.panel)); cnt = np.zeros(len(t.panel))
    for s in src:
        a_, b_ = s.da.astype(float), s.db.astype(float)
        r = np.einsum('ij,ij->i', a_, b_) / np.maximum(np.linalg.norm(a_, axis=1) * np.linalg.norm(b_, axis=1), 1e-12)
        rep[s.rows] += r
        cnt[s.rows] += 1
    rep = np.where(cnt > 0, rep / np.maximum(cnt, 1), 0.0)[t.T.rows]
    ncov = cnt[t.T.rows]
    gi = {g: i for i, g in enumerate(t.axis)}
    col = np.array([gi.get(x, -1) for x in t.targets])
    texpr = np.log1p(np.where(col >= 0, t.T.control[np.maximum(col, 0)], 0.0) * 1e6)
    cosIF = np.einsum('ij,ij->i', I, F) / np.maximum(nI * nF, 1e-12)
    X = np.column_stack([np.log1p(nF), np.log1p(nI), A, ncov, rep, t.ess, texpr, cosIF])
    D = U[:, t.keep]
    ta, tb = t.ta, t.tb
    proj = np.einsum('ij,ij->i', D, 0.5 * (ta + tb))
    live = (nI > 0) & (nF > 0)
    hand = nF ** 0.5 * np.clip(A, 0.02, None) * (1 + 2 * t.ess)
    return X[live], proj[live], hand[live], float((ta[live] * tb[live]).sum())


def C_of(amp, proj, e_true):
    return float((amp * proj).sum() / np.sqrt((amp ** 2).sum() * e_true))


def main():
    from sklearn.ensemble import GradientBoostingRegressor
    names = ['vcc2025_h1', 'orion_hct116', 'orion_hek293t', 'viperturb_k562']
    data = {}
    for n in names:
        t = Truth(n)
        data[n] = features(t)
        print(f'{n}: {len(data[n][1])} targets', flush=True)
    rows = []
    for held in names:
        Xtr = np.vstack([data[n][0] for n in names if n != held])
        # Projection scale differs by truth (its own noise level); standardise within truth.
        ytr = np.concatenate([data[n][1] / np.std(data[n][1]) for n in names if n != held])
        model = GradientBoostingRegressor(n_estimators=200, max_depth=2, learning_rate=0.05, subsample=0.8,
                                          random_state=0).fit(Xtr, ytr)
        X, proj, hand, e = data[held]
        pred = np.clip(model.predict(X), 0.0, None)
        rows.append((held, C_of(hand, proj, e), C_of(pred + 1e-6, proj, e), C_of(np.clip(proj, 0, None), proj, e),
                     C_of(np.sqrt(pred + 1e-6) * hand, proj, e)))
        print(f'{held:16s} hand {rows[-1][1]:.4f}  model {rows[-1][2]:.4f}  hand x sqrt(model) {rows[-1][4]:.4f}  oracle {rows[-1][3]:.4f}', flush=True)
    r = np.array([x[1:] for x in rows])
    print(f'MEAN             hand {r[:, 0].mean():.4f}  model {r[:, 1].mean():.4f}  hand x sqrt(model) {r[:, 3].mean():.4f}  oracle {r[:, 2].mean():.4f}')
    full = GradientBoostingRegressor(n_estimators=200, max_depth=2, learning_rate=0.05, subsample=0.8, random_state=0)
    full.fit(np.vstack([data[n][0] for n in names]), np.concatenate([data[n][1] / np.std(data[n][1]) for n in names]))
    print('feature importances:', dict(zip(['log_fused_norm', 'log_inc_norm', 'agreement', 'n_sources', 'source_reproducibility',
                                            'essentiality', 'target_expr', 'cos_inc_fused'], np.round(full.feature_importances_, 3))))


if __name__ == '__main__':
    main()
