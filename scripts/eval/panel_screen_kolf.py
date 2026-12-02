"""PC-cleaned KOLF in production's pooled pipeline: does removing its study-level axes make it worth more weight?

KOLF (iPSC) carries the largest target-specific energy on the 2026 panel, but raw it agrees with non-stem sources
at only r 0.03-0.08 on panel targets. Removing the top 3 PCs of its NON-panel responses (computed from the corpus's
two halves; the first two hold 15% and 7.7% of the variance) lifts that agreement to 0.17-0.28 -- as transferable
as the other sources (journal 10-17). A competitor discloses using "KOLF2.1J iPSC (PC-cleaned)".

The cleaning is a fixed linear projection, so it is applied to KOLF's pooled effect and to both halves (SE shrinkage
and the weak transform's z read the halves). Production's pipeline otherwise as in `panel_screen_combo.py`. KOLF
cannot be its own destination, so the screen runs on the other four control-bearing destinations.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys
from dataclasses import replace

import numpy as np
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from vcc26.pooled_fusion import agreement, fuse, load_source, reexpress, se_shrink  # noqa: E402
from blend_bulk_abc import TS, control_pca_smooth, weak_ctrl_deflate, weak_pds_transform  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_combo import FAMILY, PROD  # noqa: E402
from xcontext_gate import Corpus, mse_raw, pds_of  # noqa: E402
from xcontext_rank_ceiling import randomized_rsv  # noqa: E402


def kolf_axes(c, k, n=3000, seed=0):
    """Top-k PCs (full challenge axis) of KOLF's responses to NON-panel targets."""
    panel = set(challenge.panel())
    rows = [t for t in c.rows('kolf2026') if t not in panel]
    rng = np.random.default_rng(seed)
    pick = [rows[i] for i in rng.choice(len(rows), min(n, len(rows)), replace=False)]
    g = np.flatnonzero(c.mask('kolf2026'))
    A, B = c.halves('kolf2026', pick, g)
    M = ((A + B) / 2).astype(np.float32)
    M -= M.mean(axis=0)
    Vg = randomized_rsv(M, k)
    V = np.zeros((k, len(challenge.axis())))
    V[:, g] = Vg
    return V


def clean(src, V):
    proj = lambda X: X - (X @ V.T) @ V
    return replace(src, d=proj(src.d.astype(np.float64)), da=proj(src.da.astype(np.float64)),
                   db=proj(src.db.astype(np.float64)))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--dests', default='orion_hct116,orion_hek293t,replogle_k562_gwps,telohaec_schnitzler')
    p.add_argument('--k', type=int, default=3)
    p.add_argument('--weights', default='0.5,1,2,4')
    p.add_argument('--combo', action='store_true', help='production / lever / clean KOLF 0.5 / both, only')
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261017/panel_screen_kolf.json')
    a = p.parse_args()
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    V = kolf_axes(c, a.k)
    kw = [float(x) for x in a.weights.split(',')]
    rows = []
    for d in a.dests.split(','):
        gd = np.flatnonzero(c.mask(d))
        cand = [t for t in c.rows(d) if t in pset]
        A, B = c.halves(d, cand, gd)
        e = np.einsum('ij,ij->i', A, B)
        targets = [t for t, ok in zip(cand, e > 0) if ok]
        A, B = A[e > 0], B[e > 0]
        z = np.load(ATLAS / d / 'controls.npz')
        counts = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
        share = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
        share /= share.sum()
        base = np.log1p(TS * share)
        fam, lab = c.screens[d]['family'], c.screens[d]['lab']
        names = [n for n in PROD
                 if n != d and (c.screens[n]['family'] if n in c.screens else FAMILY[n][0]) != fam
                 and (c.screens[n]['lab'] if n in c.screens else FAMILY[n][1]) != lab]
        loaded = {n: load_source(n, targets, axis, center=True) for n in names}
        feat = np.array([i for i, gname in enumerate(axis[gd]) if gname not in pset])
        cis_mask = neighbours(targets, axis, 10_000)

        def run(raw_by_name, weights, lever_k=0):
            raw = list(raw_by_name.values())
            srcs = [se_shrink(reexpress(s, share, 'sens'), 1.5) for s in raw]
            fused, _ = fuse(srcs, weights, len(targets), len(axis))
            fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
            nF = np.linalg.norm(fused, axis=1, keepdims=True)
            agr = np.clip(np.nan_to_num(agreement(srcs, len(targets)), nan=0.0), 0.02, None)[:, None]
            P = fused / np.maximum(nF, 1e-12) * nF ** 0.5 * agr
            P = control_pca_smooth(P, counts, targets, axis, 100, 0.3, 0.2)
            P[cis_mask & (P < 0)] *= 8.0
            if lever_k:
                P, _ = weak_ctrl_deflate(P, counts, targets, axis, lever_k, 0.8, 0.0)
            P, _ = weak_pds_transform(P, raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
            Q = P[:, gd]
            return {'mse': mse_raw(Q, A, B), 'pds': pds_of(Q[:, feat], A[:, feat], B[:, feat])}

        res = {'dest': d, 'n_targets': len(targets), 'arms': {}}
        res['arms']['production (raw KOLF 0.5)'] = run(loaded, {n: PROD[n] for n in names})
        cleaned = dict(loaded)
        cleaned['kolf2026'] = clean(loaded['kolf2026'], V)
        if a.combo:
            w0 = {n: PROD[n] for n in names}
            res['arms']['lever k30'] = run(loaded, w0, lever_k=30)
            res['arms']['clean KOLF 0.5'] = run(cleaned, w0)
            res['arms']['lever + clean KOLF 0.5'] = run(cleaned, w0, lever_k=30)
            kw = []
        for w in kw:
            weights = {n: PROD[n] for n in names}
            weights['kolf2026'] = w
            res['arms'][f'clean KOLF {w:g}'] = run(cleaned, weights)
        for w in (() if a.combo else (2.0,)):
            weights = {n: PROD[n] for n in names}
            weights['kolf2026'] = w
            res['arms'][f'raw KOLF {w:g} (control)'] = run(loaded, weights)
        rows.append(res)
        b = res['arms']['production (raw KOLF 0.5)']
        print(f'\n{d} (n={len(targets)})', flush=True)
        for name, m in res['arms'].items():
            print(f'   {name:26s} pds {m["pds"]:.4f} ({m["pds"] - b["pds"]:+.4f})   mse {m["mse"]:.4f} '
                  f'({m["mse"] - b["mse"]:+.4f})', flush=True)
    print('\n=== vs production ===')
    for name in [n for n in rows[0]['arms'] if not n.startswith('production')]:
        dp = np.array([r['arms'][name]['pds'] - r['arms']['production (raw KOLF 0.5)']['pds'] for r in rows])
        dm = np.array([r['arms'][name]['mse'] - r['arms']['production (raw KOLF 0.5)']['mse'] for r in rows])
        print(f'   {name:26s} pds up {int((dp > 0).sum())}/{len(rows)} mean {dp.mean():+.4f} | mse not raised '
              f'{int((dm <= 0).sum())}/{len(rows)} mean {dm.mean():+.5f}')
    a.out.write_text(json.dumps(rows, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
