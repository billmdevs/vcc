"""On-panel screen for pooled-channel levers, held-out destinations that carry their own control cells.

Our gate scores each held-out screen on its OWN most responsive targets, which for the 2026 panel (~300
transcriptional regulators, near-inert in most sources) never looks at the targets the board scores. This
screen restricts every destination to the PANEL targets it covers with positive split-half energy <A, B> > 0,
excludes same-family and same-lab siblings from the sources, and scores in the scorer's own space (the corpus
stores log1p(5e4 p) - log1p(5e4 p_ctrl) per independent half).

Baseline arm = production source weights (the 8 base screens; VIPerturb as its filtered corpus screen). Every
lever is applied on top of that same fusion, so each delta is the lever alone. A screen, not a forecast: the
baseline omits production's incumbent blend, re-expression, cis boost and weak-target transform.

William's v37a lever (public description, board 0.2888, raw pds 0.848): on the weaker 80% of targets the bulk
effect is down-weighted along the context's top control-cell axes and tilted away from the cross-cell-type
generic response, energy kept. Here: rows ranked by fused norm (= cross-source agreement); weak rows keep a
fraction `r` of their component in the span of the destination's top-k control-cell PCs, optionally lose their
projection on the cross-cell-type generic (mean of the allowed sources' unit mean responses), then are rescaled
to their original norm.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys

import numpy as np

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from xcontext_gate import Corpus, fuse, mse_raw, pds_of, unit  # noqa: E402
from xcontext_program_activity import control_cells  # noqa: E402
from xcontext_rank_ceiling import randomized_rsv  # noqa: E402

PROD_W = {'replogle_k562_gwps': 1, 'viperturb_k562_filtered': 1, 'orion_hct116': 2, 'orion_hek293t': 2,
          'kolf2026': 0.5, 'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1}
DESTS = ['orion_hct116', 'orion_hek293t', 'replogle_k562_gwps', 'tcell_rest', 'telohaec_schnitzler', 'kolf2026']


def source_generic(c, s, genes, n_max=1500, seed=0):
    """Unit mean response of screen `s` over a sample of its targets (uncentred): its generic."""
    r = c.rows(s)
    names = list(r)
    rng = np.random.default_rng(seed)
    pick = [names[i] for i in rng.choice(len(names), size=min(n_max, len(names)), replace=False)]
    A, B = c.halves(s, pick, genes)
    g = ((A + B) / 2).mean(axis=0)
    g[~c.mask(s)[genes]] = 0.0
    return unit(g)


def william(P, weak, V, r, g):
    """Weak rows: keep fraction r of the control-PC component, drop the generic projection, keep energy."""
    Q = P.copy()
    norm = np.linalg.norm(P, axis=1, keepdims=True)
    X = Q[weak]
    if V is not None:
        X = X - (1.0 - r) * (X @ V.T) @ V
    if g is not None:
        X = X - np.outer(X @ g, g)
    nx = np.linalg.norm(X, axis=1, keepdims=True)
    Q[weak] = X / np.maximum(nx, 1e-12) * norm[weak]
    return Q


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--weak-share', type=float, default=0.8)
    p.add_argument('--dests', default=','.join(DESTS))
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261017/panel_screen_william.json')
    a = p.parse_args()
    c = Corpus(a.corpus)
    panel = set(challenge.panel())
    axis = challenge.axis()
    arms = [('base', 0, 1.0, False), ('tilt only', 0, 1.0, True)]
    for k in (10, 30):
        for r in (0.0, 0.3):
            arms.append((f'k{k} r{r}', k, r, False))
            arms.append((f'k{k} r{r} +tilt', k, r, True))
    rows = []
    for d in a.dests.split(','):
        genes = np.flatnonzero(c.mask(d))
        Y = control_cells(d, genes)
        if Y is None:
            print(f'\n{d}: no usable control cells on disk, skipped', flush=True)
            continue
        targets = [t for t in c.rows(d) if t in panel]
        A, B = c.halves(d, targets, genes)
        e = np.einsum('ij,ij->i', A, B)
        P, nz, used = fuse(c, d, targets, genes, weights=PROD_W)
        ok = (e > 0) & nz
        A, B, P = A[ok], B[ok], P[ok]
        feat = np.array([i for i, gname in enumerate(axis[genes]) if gname not in panel])
        strength = np.linalg.norm(P, axis=1)
        weak = strength <= np.quantile(strength, a.weak_share)
        Vs = {k: randomized_rsv(Y, k) for k in (10, 30)}
        g = unit(np.mean([source_generic(c, s, genes) for s in used], axis=0))
        res = {'dest': d, 'n_targets': int(ok.sum()), 'sources': used, 'arms': {}}
        for name, k, r, tilt in arms:
            Q = P if name == 'base' else william(P, weak, Vs.get(k), r, g if tilt else None)
            res['arms'][name] = {'mse': mse_raw(Q, A, B), 'pds': pds_of(Q[:, feat], A[:, feat], B[:, feat])}
        rows.append(res)
        b = res['arms']['base']
        print(f'\n{d}  (n={res["n_targets"]} panel targets, base mse {b["mse"]:.4f} pds {b["pds"]:.4f})', flush=True)
        for name in res['arms']:
            if name == 'base':
                continue
            m = res['arms'][name]
            print(f'   {name:18s} d_pds {m["pds"] - b["pds"]:+.4f}   d_mse {m["mse"] - b["mse"]:+.4f}', flush=True)

    print('\n=== summary over destinations: pds wins / mse not-worse, mean deltas ===')
    names = [n for n, *_ in arms if n != 'base']
    for name in names:
        dp = np.array([r['arms'][name]['pds'] - r['arms']['base']['pds'] for r in rows])
        dm = np.array([r['arms'][name]['mse'] - r['arms']['base']['mse'] for r in rows])
        print(f'   {name:18s} pds up {int((dp > 0).sum())}/{len(rows)}  mse not worse {int((dm <= 0).sum())}/{len(rows)}'
              f'   mean d_pds {dp.mean():+.4f}  mean d_mse {dm.mean():+.4f}')
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(rows, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
