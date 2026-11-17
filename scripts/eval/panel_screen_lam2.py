"""The incumbent's share of the pooled direction, re-tested without the 10-17 screen's biases (review #6, 10-19).

`panel_screen_lam.py` (10-17) found lam 1.0 (no incumbent) unsupported, but it fused the OLD 8 sources, kept the
incumbent's own-gene knockdown, and scored mse with each target's own gene in -- which the board drops (cell-eval2
#172) -- so removing the incumbent was charged for an on-target spike the board never scores. Here: BREADTH's
sources, the lever, the incumbent proxy with each row's own gene zeroed (as production's sources are), and mse both
ways (`mse_off` = board definition, `mse_own` = own gene kept, which has matched the board's sign 3/3).

It also separates the two things the 10-19 board win changed at once: mixing v3 into u at 0.3 cut the incumbent's
effective share from 0.50 to 0.35. `lam 0.65` gives the same incumbent share with no model.

Incumbent proxy for a held-out screen: the mean of the Sept-29 incumbent's A/B/C effects, re-expressed at the
destination's share (as `blend_bulk_abc.py` does for a challenge context). Clean destinations are those it never saw:
KOLF, TeloHAEC and both H1 screens; HCT116 / HEK293T / GWPS are inside it (reported, marked LEAKY).
"""
from __future__ import annotations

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
from blend_bulk_abc import TS, control_pca_smooth, weak_ctrl_deflate, weak_pds_transform  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_combo import FAMILY  # noqa: E402
from panel_screen_v3 import BREADTH  # noqa: E402
from xcontext_gate import Corpus, mse_raw, pds_of, unit  # noqa: E402

INC = Path.home() / 'vcc-data/campaign/20261017/final_base8/effects'
CACHE = Path.home() / 'vcc-data/campaign/20261018/v3_preds'
LEAKY = {'orion_hct116', 'orion_hek293t', 'replogle_k562_gwps'}
CLEAN = ['kolf2026', 'telohaec_schnitzler', 'whitehead_h1', 'vcc2025_h1_full']


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=Path.home() / 'vcc-data/corpus_xctx')
    p.add_argument('--dests', default=','.join(CLEAN + sorted(LEAKY)))
    p.add_argument('--arms', choices=['lam', 'pooled2'], default='lam',
                   help="'pooled2': on top of r20a's pooled config -- amplitude x the target's own expression in the "
                        "destination, joint-evidence gating and a soft threshold in the weak-row transform (review #7)")
    p.add_argument('--out', type=Path, default=Path.home() / 'vcc-data/campaign/20261018/panel_screen_lam2.json')
    a = p.parse_args()
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    inc_t = np.load(INC / 'A.npz')['targets'].astype(str)
    inc_lfc = np.mean([np.load(INC / f'{x}.npz')['lfc'].astype(np.float64) for x in 'ABC'], axis=0)
    inc_row = {t: i for i, t in enumerate(inc_t)}
    rows = []
    for d in a.dests.split(','):
        gd = np.flatnonzero(c.mask(d))
        cand = [t for t in c.rows(d) if t in pset]
        A, B = c.halves(d, cand, gd)
        e = np.einsum('ij,ij->i', A, B)
        targets = [t for t, ok in zip(cand, e > 0) if ok]
        A, B = A[e > 0], B[e > 0]
        assert all(t in inc_row for t in targets)
        z = np.load(ATLAS / d / 'controls.npz')
        counts = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
        share = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
        share /= share.sum()
        base = np.log1p(TS * share)
        q = share[None, :] * np.exp2(inc_lfc[[inc_row[t] for t in targets]])
        q /= q.sum(axis=1, keepdims=True)
        inc = np.log1p(TS * q) - base[None, :]
        gpos_all = {g: i for i, g in enumerate(axis)}
        for r, t in enumerate(targets):                      # zero the incumbent's own-gene spike, as sources are
            j = gpos_all.get(t)
            if j is not None:
                inc[r, j] = 0.0
        fam, lab = c.screens[d]['family'], c.screens[d]['lab']
        names = [n for n in BREADTH
                 if n != d and (c.screens[n]['family'] if n in c.screens else FAMILY[n][0]) != fam
                 and (c.screens[n]['lab'] if n in c.screens else FAMILY[n][1]) != lab]
        raw = [load_source(n, targets, axis, center=True) for n in names]
        srcs = [se_shrink(reexpress(s, share, 'sens'), 1.5) for s in raw]
        fused, _ = fuse(srcs, {n: BREADTH[n] for n in names}, len(targets), len(axis))
        fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
        nI = np.linalg.norm(inc, axis=1, keepdims=True)
        nF = np.linalg.norm(fused, axis=1, keepdims=True)
        agr = np.clip(np.nan_to_num(agreement(srcs, len(targets)), nan=0.0), 0.02, None)[:, None]
        amp = np.where(nF > 0, nF, nI) ** 0.5 * agr
        cis_mask = neighbours(targets, axis, 10_000)
        drop = pset | set(targets)
        feat = np.array([i for i, gname in enumerate(axis[gd]) if gname not in drop])
        gpos = {gname: i for i, gname in enumerate(axis[gd])}
        own = np.array([gpos.get(t, -1) for t in targets])
        orow = np.flatnonzero(own >= 0)
        A0, B0 = A.copy(), B.copy()
        A0[orow, own[orow]] = 0.0
        B0[orow, own[orow]] = 0.0

        def model(tag):
            f = CACHE / f'{d}{tag}_lam2_s012.npz'
            with np.load(f) as z_:
                assert list(z_['targets'].astype(str)) == targets
                P = z_['pred'].astype(np.float64)
            M = np.zeros((len(targets), len(axis)))
            M[:, gd] = unit(P).mean(axis=0)
            return unit(M)
        m3, m5 = model(''), model('_v5')

        def mix(u, m, w):
            has = np.linalg.norm(m, axis=1) > 0
            out = u.copy()
            out[has] = unit((1 - w) * u[has] + w * m[has])
            return out

        tpos = np.array([gpos_all.get(t, -1) for t in targets])
        s_t = np.ones(len(targets))
        s_t[tpos >= 0] = TS * share[tpos[tpos >= 0]] / (1 + TS * share[tpos[tpos >= 0]])

        def run(lam, w3=0.0, w5end=0.0, ampx=0.0, gate='votes', soft=False):
            u = unit((1 - lam) * unit(inc) + lam * unit(fused))
            if w3 > 0:
                u = mix(u, m3, w3)
            a_ = amp * (s_t[:, None] ** ampx) if ampx else amp
            P = control_pca_smooth(u * a_, counts, targets, axis, 100, 0.3, 0.2)
            P[cis_mask & (P < 0)] *= 8.0
            P, _ = weak_ctrl_deflate(P, counts, targets, axis, 30, 0.8, 0.0)
            P, _ = weak_pds_transform(P, raw, targets, axis, share, 0.8, 0.5, 300, 1.0, gate=gate, soft=soft)
            if w5end > 0:
                n_ = np.linalg.norm(P, axis=1, keepdims=True)
                P = n_ * mix(unit(P), m5, w5end)
            Q = P[:, gd]
            Q0 = Q.copy()
            Q0[orow, own[orow]] = 0.0
            return {'pds': pds_of(Q[:, feat], A[:, feat], B[:, feat]), 'mse_off': mse_raw(Q0, A0, B0),
                    'mse_own': mse_raw(Q, A, B)}

        if a.arms == 'pooled2':
            ref = 'r20a pooled (lam 0.5 + v3u + v5end)'
            arms = {ref: run(0.5, 0.3, 0.3),
                    '+ amp x s_target^0.5': run(0.5, 0.3, 0.3, ampx=0.5),
                    '+ amp x s_target': run(0.5, 0.3, 0.3, ampx=1.0),
                    '+ joint-z gating': run(0.5, 0.3, 0.3, gate='jointz'),
                    '+ soft threshold': run(0.5, 0.3, 0.3, soft=True),
                    '+ joint-z gating + soft': run(0.5, 0.3, 0.3, gate='jointz', soft=True)}
        else:
            ref = 'lam 0.5 (production)'
            arms = {'lam 0.5 (production)': run(0.5), 'lam 0.65': run(0.65), 'lam 0.8': run(0.8), 'lam 1.0': run(1.0),
                    'lam 0.5 + v3u (10-19 best)': run(0.5, 0.3),
                    'lam 0.5 + v3u + v5end (10-20 slot 1)': run(0.5, 0.3, 0.3),
                    'lam 0.8 + v3u + v5end': run(0.8, 0.3, 0.3), 'lam 1.0 + v3u + v5end': run(1.0, 0.3, 0.3)}
        res = {'dest': d, 'leaky': d in LEAKY, 'n_targets': len(targets), 'arms': arms}
        rows.append(res)
        b = arms[ref]
        print(f'\n{d}{"  [LEAKY]" if d in LEAKY else ""}  n={len(targets)}', flush=True)
        for name, m in arms.items():
            print(f'   {name:38s} pds {m["pds"] - b["pds"]:+.4f}   mse_off {m["mse_off"] - b["mse_off"]:+.5f}   '
                  f'mse_own {m["mse_own"] - b["mse_own"]:+.5f}', flush=True)
        a.out.write_text(json.dumps(rows, indent=1))
    ref = next(iter(rows[0]['arms']))
    for label, sel in (('CLEAN', [r for r in rows if not r['leaky']]), ('ALL', rows)):
        print(f'\n=== {label} ({len(sel)}) vs {ref} ===')
        for name in rows[0]['arms']:
            dp = np.array([r['arms'][name]['pds'] - r['arms'][ref]['pds'] for r in sel])
            do = np.array([r['arms'][name]['mse_off'] - r['arms'][ref]['mse_off'] for r in sel])
            dw = np.array([r['arms'][name]['mse_own'] - r['arms'][ref]['mse_own'] for r in sel])
            print(f'   {name:38s} pds up {int((dp > 0).sum())}/{len(sel)} {dp.mean():+.4f} | mse_off ok '
                  f'{int((do <= 0).sum())}/{len(sel)} {do.mean():+.5f} | mse_own ok {int((dw <= 0).sum())}/{len(sel)} {dw.mean():+.5f}')
    print('wrote', a.out)


if __name__ == '__main__':
    main()
