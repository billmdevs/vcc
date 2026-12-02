"""The v5 END mix's weight and ensemble size, on top of r20b's pooled config (10-21 slot-1 screen, pre-registered 10-20).

r20a mixed the v5 entry model into the FINAL pooled rows (after the weak transform, row norms kept) at w 0.3 with the
400-step x 3-seed ensemble -- the only setting ever tried -- and the board paid +0.01003. This screen sweeps
w in {0.3, 0.4, 0.5, 0.6} x ensemble in {400x3, 1000x5, all 8}, with everything else r20b's pooled config: incumbent
lam 0.5 (selection regime only) and the v3 ensemble into u at 0.3. Every model prediction comes from the cache; no
training.

Regimes (see JOURNAL 10-20 14:45 for the bar):
  --regime select   panel targets, incumbent proxy (as `panel_screen_lam2.py`), 4 CLEAN + 3 LEAKY destinations
  --regime confirm  own top-300 responders on 5 screens + VIPerturb K562 panel targets, no incumbent
                    (as `panel_screen_v3.py`, the 10-19 confirmation)
mse is reported both ways: `mse_off` drops each row's own gene (board definition), `mse_own` keeps it.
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
from blend_bulk_abc import TS, control_pca_smooth, weak_ctrl_deflate, weak_pds_transform  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_combo import FAMILY  # noqa: E402
from panel_screen_v3 import BREADTH  # noqa: E402
from xcontext_gate import Corpus, best_scale, mse_at, mse_raw, pds_of, unit  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

INC = DATA_ROOT / 'campaign/20261017/final_base8/effects'
CACHE = DATA_ROOT / 'campaign/20261018/v3_preds'
LEAKY = ['orion_hct116', 'orion_hek293t', 'replogle_k562_gwps']
CLEAN = ['kolf2026', 'telohaec_schnitzler', 'whitehead_h1', 'vcc2025_h1_full']
CONFIRM = [('orion_hct116', 'resp'), ('orion_hek293t', 'resp'), ('replogle_k562_gwps', 'resp'),
           ('telohaec_schnitzler', 'resp'), ('kolf2026', 'resp'), ('viperturb_k562_filtered', 'panel')]
WS = (0.3, 0.4, 0.5, 0.6)
ENS = ('400x3', '1000x5', 'all8')
REF = 'w0.3 400x3 (r20b)'
REF_U = 'u v3 w0.3 (r20b)'
REF_V6 = 'r20b (v5 end 0.3)'
SP, SM = 0.95062 - 0.50161, 0.98807 - 0.03729          # board anchor spans (pds, mse)


def arm_name(w, e):
    return REF if (w, e) == (0.3, '400x3') else f'w{w:g} {e}'


def load_preds(d, tag, targets):
    with np.load(CACHE / f'{d}{tag}.npz') as z:
        assert list(z['targets'].astype(str)) == targets, (d, tag)
        return z['pred'].astype(np.float64)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--regime', choices=['select', 'confirm'], required=True)
    p.add_argument('--tag', default='v6a', help="--side v6: the cached v6 arm to screen (`v6_heldout.py --tag`)")
    p.add_argument('--side', choices=['end', 'u', 'v6'], default='end',
                   help="'u': vary the model mixed INTO u (end mix fixed at r20b's v5 400x3 w0.3)")
    p.add_argument('--only', default='', help='comma-separated destinations to run (default: the whole regime)')
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    gpos_all = {g: i for i, g in enumerate(axis)}
    if a.regime == 'select':
        plan = [(d, 'panel') for d in CLEAN + LEAKY]
        inc_t = np.load(INC / 'A.npz')['targets'].astype(str)
        inc_lfc = np.mean([np.load(INC / f'{x}.npz')['lfc'].astype(np.float64) for x in 'ABC'], axis=0)
        inc_row = {t: i for i, t in enumerate(inc_t)}
    else:
        plan = CONFIRM
    if a.only:
        plan = [x for x in plan if x[0] in set(a.only.split(','))]
    rows = []
    for d, kind in plan:
        gd = np.flatnonzero(c.mask(d))
        cand = [t for t in c.rows(d) if t in pset] if kind == 'panel' else responsive(c, d, gd, 300)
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
        names = [n for n in BREADTH
                 if n != d and (c.screens[n]['family'] if n in c.screens else FAMILY[n][0]) != fam
                 and (c.screens[n]['lab'] if n in c.screens else FAMILY[n][1]) != lab]
        raw = [load_source(n, targets, axis, center=True) for n in names]
        srcs = [se_shrink(reexpress(s, share, 'sens'), 1.5) for s in raw]
        fused, _ = fuse(srcs, {n: BREADTH[n] for n in names}, len(targets), len(axis))
        fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
        nF = np.linalg.norm(fused, axis=1, keepdims=True)
        agr = np.clip(np.nan_to_num(agreement(srcs, len(targets)), nan=0.0), 0.02, None)[:, None]
        if a.regime == 'select':                         # incumbent proxy, own-gene spike zeroed (as lam2)
            assert all(t in inc_row for t in targets)
            q = share[None, :] * np.exp2(inc_lfc[[inc_row[t] for t in targets]])
            q /= q.sum(axis=1, keepdims=True)
            inc = np.log1p(TS * q) - base[None, :]
            for r, t in enumerate(targets):
                j = gpos_all.get(t)
                if j is not None:
                    inc[r, j] = 0.0
            nI = np.linalg.norm(inc, axis=1, keepdims=True)
            amp = np.where(nF > 0, nF, nI) ** 0.5 * agr
            u0 = unit(0.5 * unit(inc) + 0.5 * unit(fused))
        else:
            amp = nF ** 0.5 * agr
            u0 = fused / np.maximum(nF, 1e-12)
        cis_mask = neighbours(targets, axis, 10_000)
        drop = pset | set(targets)
        feat = np.array([i for i, g in enumerate(axis[gd]) if g not in drop])
        gpos = {g: i for i, g in enumerate(axis[gd])}
        own = np.array([gpos.get(t, -1) for t in targets])
        orow = np.flatnonzero(own >= 0)
        A0, B0 = A.copy(), B.copy()
        A0[orow, own[orow]] = 0.0
        B0[orow, own[orow]] = 0.0

        pre = '' if kind == 'panel' else '_resp300'

        def ens(*preds):
            M = np.zeros((len(targets), len(axis)))
            M[:, gd] = np.concatenate([unit(P) for P in preds]).mean(axis=0)
            return unit(M)
        p3 = load_preds(d, f'{pre}_lam2_s012', targets)
        p5a = load_preds(d, f'{pre}_v5_lam2_s012', targets)
        p5b = load_preds(d, f'{pre}_steps1000_v5_lam2_s01234', targets)
        m3 = ens(p3)
        m5 = {'400x3': ens(p5a), '1000x5': ens(p5b), 'all8': ens(p5a, p5b)}

        def mix(u, m, w):
            has = np.linalg.norm(m, axis=1) > 0
            out = u.copy()
            out[has] = unit((1 - w) * u[has] + w * m[has])
            return out

        def pooled(u):
            P = control_pca_smooth(u * amp, counts, targets, axis, 100, 0.3, 0.2)
            P[cis_mask & (P < 0)] *= 8.0
            P, _ = weak_ctrl_deflate(P, counts, targets, axis, 30, 0.8, 0.0)
            P, _ = weak_pds_transform(P, raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
            return P

        def end(P, m, w):
            return np.linalg.norm(P, axis=1, keepdims=True) * mix(unit(P), m, w)
        P = pooled(mix(u0, m3, 0.3))

        def score(Pf, s_off, s_own):
            Q = Pf[:, gd]
            Q0 = Q.copy()
            Q0[orow, own[orow]] = 0.0
            # mse_* (oracle scale per arm) kept for comparison with earlier screens; mse_*_s1 = as emitted (s = 1);
            # mse_*_sref = the reference arm's fitted scale, shared by every arm (10-21 repair)
            return {'pds': pds_of(Q[:, feat], A[:, feat], B[:, feat]), 'mse_off': mse_raw(Q0, A0, B0),
                    'mse_own': mse_raw(Q, A, B), 'mse_off_s1': mse_at(Q0, A0, B0, 1.0),
                    'mse_own_s1': mse_at(Q, A, B, 1.0), 'mse_off_sref': mse_at(Q0, A0, B0, s_off),
                    'mse_own_sref': mse_at(Q, A, B, s_own), 's_off_oracle': best_scale(Q0, A0, B0)}
        if a.side == 'end':
            preds = {arm_name(w, en): end(P, m5[en], w) for en in ENS for w in WS}
            preds['no end mix (10-19 best)'] = P
        elif a.side == 'v6':
            m6 = ens(load_preds(d, f'{pre}_{a.tag}_lam2_s012', targets))
            preds = {REF_V6: end(P, m5['400x3'], 0.3),
                     f'{a.tag} end 0.3': end(P, m6, 0.3),
                     f'{a.tag} end 0.4': end(P, m6, 0.4),
                     f'{a.tag} end 0.5': end(P, m6, 0.5),
                     f'{a.tag} alone': end(P, m6, 1.0),
                     f'{a.tag} + v5 end 0.3': end(P, ens(p5a, load_preds(d, f'{pre}_{a.tag}_lam2_s012', targets)), 0.3)}
        else:
            e5 = m5['400x3']
            us = {REF_U: (m3, 0.3), 'u v5 w0.3': (e5, 0.3), 'u v5-1000x5 w0.3': (m5['1000x5'], 0.3),
                  'u v3+v5 w0.3': (ens(p3, p5a), 0.3), 'u v3+v5 w0.45': (ens(p3, p5a), 0.45),
                  'u v3+v5-1000x5 w0.3': (ens(p3, p5b), 0.3), 'u v3+v5-1000x5 w0.45': (ens(p3, p5b), 0.45)}
            preds = {k: (end(P, e5, 0.3) if k == REF_U else end(pooled(mix(u0, m, w)), e5, 0.3))
                     for k, (m, w) in us.items()}
        ref_name = {'u': REF_U, 'v6': REF_V6}.get(a.side, REF)
        Qr = preds[ref_name][:, gd]
        Qr0 = Qr.copy()
        Qr0[orow, own[orow]] = 0.0
        s_off, s_own = best_scale(Qr0, A0, B0), best_scale(Qr, A, B)
        arms = {k: score(v, s_off, s_own) for k, v in preds.items()}
        tagd = f'{d}' + ('' if kind == 'panel' else ' [resp300]') + (' [LEAKY]' if d in LEAKY and a.regime == 'select' else '')
        rows.append({'dest': d, 'kind': kind, 'leaky': a.regime == 'select' and d in LEAKY,
                     'n_targets': len(targets), 'arms': arms})
        b = arms[next(iter(arms)) if a.side in ('u', 'v6') else REF]
        print(f'\n{tagd}  n={len(targets)}', flush=True)
        print(f'   reference scale fitted on truth: s_off {s_off:.3f}, s_own {s_own:.3f}', flush=True)
        for name, m in arms.items():
            print(f'   {name:26s} pds {m["pds"] - b["pds"]:+.4f}   mse_off {m["mse_off"] - b["mse_off"]:+.5f}   '
                  f'mse_own {m["mse_own"] - b["mse_own"]:+.5f} | fixed: off_s1 {m["mse_off_s1"] - b["mse_off_s1"]:+.5f} '
                  f'off_sref {m["mse_off_sref"] - b["mse_off_sref"]:+.5f}', flush=True)
        a.out.write_text(json.dumps(rows, indent=1))
    sets = [('CLEAN', [r for r in rows if not r['leaky']]), ('ALL', rows)] if a.regime == 'select' else [('C', rows)]
    for label, sel in sets:
        ref = {'u': REF_U, 'v6': REF_V6}.get(a.side, REF)
        print(f'\n=== {label} ({len(sel)}) vs {ref} ===')
        for name in rows[0]['arms']:
            dp = np.array([r['arms'][name]['pds'] - r['arms'][ref]['pds'] for r in sel])
            do = np.array([r['arms'][name]['mse_off'] - r['arms'][ref]['mse_off'] for r in sel])
            dw = np.array([r['arms'][name]['mse_own'] - r['arms'][ref]['mse_own'] for r in sel])
            print(f'   {name:26s} pds up {int((dp > 0).sum())}/{len(sel)} {dp.mean():+.4f} | mse_off ok '
                  f'{int((do <= 0).sum())}/{len(sel)} {do.mean():+.5f} | mse_own ok {int((dw <= 0).sum())}/{len(sel)} '
                  f'{dw.mean():+.5f} | scaled {dp.mean() / SP - do.mean() / SM:+.4f}')
            if 'mse_off_s1' in rows[0]['arms'][name]:
                for key in ('mse_off_s1', 'mse_off_sref'):
                    dk = np.array([r['arms'][name][key] - r['arms'][ref][key] for r in sel])
                    print(f'   {"":26s}   fixed {key:12s} ok {int((dk <= 0).sum())}/{len(sel)} {dk.mean():+.5f} | '
                          f'scaled {dp.mean() / SP - dk.mean() / SM:+.4f}')
    print('wrote', a.out)


if __name__ == '__main__':
    main()
