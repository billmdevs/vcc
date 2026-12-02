"""Does William's weak-target control-PC deflation still pay once production's own pooled pipeline is applied?

`panel_screen.py` found the lever on a plain fusion (pds up on 5/5 held-out on-panel destinations). Production
already sharpens the same weakest 80% of rows with `weak_pds_transform` (consensus gating, top-300 sparsification,
Flex neighbour prior; board S7 pds +0.032). If the two exploit the same thing, the gain vanishes when stacked.

This rebuilds production's pooled direction for a held-out screen with production's own functions, in production's
order: `load_source` (centred) -> `reexpress('sens')` -> `se_shrink(1.5)` -> `fuse` -> amplitude
fused_norm^0.5 * agreement -> `control_pca_smooth(100, 0.3, 0.2)` -> cis boost x8 (10 kb) -> `weak_pds_transform(0.8,
0.5, 300, 1.0)`. Omitted, because a held-out screen has no counterpart: the Sept-29 incumbent blend and the DepMap
essentiality factor (the latter changes per-target amplitude only, which pds ignores). Same-family and same-lab
sources are excluded; truth is the corpus's two independent halves on the destination's measured genes.

Arms: P0 = through the cis boost; P1 = P0 + weak transform (= production); P2 = P1 then the lever; P3 = the lever
then the weak transform. The lever is the candidate fixed in the journal before confirmation: k = 30, r = 0.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys

import numpy as np
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from vcc26.pooled_fusion import agreement, fuse, load_source, reexpress, se_shrink  # noqa: E402
from blend_bulk_abc import TS, control_pca_smooth, weak_pds_transform  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from xcontext_gate import Corpus, mse_raw, pds_of  # noqa: E402

PROD = {'replogle_k562_gwps': 1, 'viperturb_k562': 1, 'orion_hct116': 2, 'orion_hek293t': 2, 'kolf2026': 0.5,
        'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1}
FAMILY = {'viperturb_k562': ('K562', 'viperturb_k562'),       # not in the corpus metadata
          'feng_nonfitness': ('IPSC', 'feng_nonfitness')}
DESTS = ['orion_hct116', 'orion_hek293t', 'replogle_k562_gwps', 'telohaec_schnitzler', 'kolf2026']


def control_axes(counts, axis, targets, k, max_cells=10_000, seed=0):
    """Top-k PCs of the context's control cells in the scored space on the non-panel genes (as control_pca_smooth)."""
    import torch
    keep = ~np.isin(axis, targets)
    rng = np.random.default_rng(seed)
    rows = np.sort(rng.choice(counts.shape[0], min(max_cells, counts.shape[0]), replace=False))
    x = sp.csr_matrix(counts[rows])[:, keep].astype(np.float64)
    depth = np.maximum(np.asarray(counts[rows].sum(axis=1)).ravel(), 1.0)
    x = sp.diags(TS / depth) @ x
    x.data = np.log1p(x.data)
    dev = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    xt = torch.from_numpy(x.toarray().astype(np.float32)).to(dev)
    xt -= xt.mean(dim=0, keepdim=True)
    torch.manual_seed(seed)
    _, _, v = torch.svd_lowrank(xt, q=k, niter=4)
    V = v.cpu().numpy().astype(np.float64).T          # (k, n_keep)
    del xt, v
    return keep, V


def lever(direction, keep, V, share_weak=0.8, r=0.0):
    """Weakest rows by non-panel norm: keep fraction r of their control-PC component, restore the norm."""
    out = direction.copy()
    D = out[:, keep]
    norms = np.linalg.norm(D, axis=1)
    weak = norms <= np.quantile(norms, share_weak)
    X = D[weak]
    X = X - (1.0 - r) * (X @ V.T) @ V
    X *= (norms[weak] / np.maximum(np.linalg.norm(X, axis=1), 1e-12))[:, None]
    D[weak] = X
    out[:, keep] = D
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--dests', default=','.join(DESTS))
    p.add_argument('--k', type=int, default=30)
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261017/panel_screen_combo.json')
    a = p.parse_args()
    c = Corpus(a.corpus)
    axis = challenge.axis()
    panel = list(challenge.panel())
    pset = set(panel)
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
        if counts.shape[0] < 500:
            print(f'{d}: no usable controls, skipped', flush=True)
            continue
        share = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
        share /= share.sum()
        base = np.log1p(TS * share)
        fam, lab = c.screens[d]['family'], c.screens[d]['lab']
        names = [n for n in PROD
                 if n != d and (c.screens[n]['family'] if n in c.screens else FAMILY[n][0]) != fam
                 and (c.screens[n]['lab'] if n in c.screens else FAMILY[n][1]) != lab]
        sources = [load_source(n, targets, axis, center=True) for n in names]
        raw = sources
        sources = [se_shrink(reexpress(s, share, 'sens'), 1.5) for s in sources]
        w = {n: PROD[n] for n in names}
        fused, _ = fuse(sources, w, len(targets), len(axis))
        fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
        nF = np.linalg.norm(fused, axis=1, keepdims=True)
        u = fused / np.maximum(nF, 1e-12)
        agr = np.clip(np.nan_to_num(agreement(sources, len(targets)), nan=0.0), 0.02, None)[:, None]
        direction = u * (nF ** 0.5) * agr
        direction = control_pca_smooth(direction, counts, targets, axis, 100, 0.3, 0.2)
        cis = neighbours(targets, axis, 10_000) & (direction < 0)
        direction[cis] *= 8.0
        P0 = direction
        P1, _ = weak_pds_transform(P0, raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
        keep, V = control_axes(counts, axis, targets, a.k)
        P2 = lever(P1, keep, V)
        P3, _ = weak_pds_transform(lever(P0, keep, V), raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
        feat = np.array([i for i, gname in enumerate(axis[gd]) if gname not in pset])
        res = {'dest': d, 'n_targets': len(targets), 'sources': names, 'arms': {}}
        for name, P in (('P0 pre-weak', P0), ('P1 production', P1), ('P2 prod+lever', P2), ('P3 lever+prod', P3)):
            Q = P[:, gd]
            res['arms'][name] = {'mse': mse_raw(Q, A, B), 'pds': pds_of(Q[:, feat], A[:, feat], B[:, feat])}
        rows.append(res)
        b = res['arms']['P1 production']
        print(f'\n{d} (n={len(targets)}; sources {",".join(names)})', flush=True)
        for name, m in res['arms'].items():
            print(f'   {name:15s} pds {m["pds"]:.4f} ({m["pds"] - b["pds"]:+.4f})   mse {m["mse"]:.4f} '
                  f'({m["mse"] - b["mse"]:+.4f})', flush=True)
    print('\n=== vs production (P1) ===')
    for name in ('P0 pre-weak', 'P2 prod+lever', 'P3 lever+prod'):
        dp = np.array([r['arms'][name]['pds'] - r['arms']['P1 production']['pds'] for r in rows])
        dm = np.array([r['arms'][name]['mse'] - r['arms']['P1 production']['mse'] for r in rows])
        print(f'   {name:15s} pds up {int((dp > 0).sum())}/{len(rows)} mean {dp.mean():+.4f} | '
              f'mse not raised {int((dm <= 0).sum())}/{len(rows)} mean {dm.mean():+.5f}')
    a.out.write_text(json.dumps(rows, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
