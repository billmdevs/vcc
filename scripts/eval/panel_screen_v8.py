"""Bill's 10-31 item 7b on the 10 NON-LEAKY views of the pooled screen (pre-registered JOURNAL 10-31 17:04).

Views, sources, incumbent, models and the reference arm are `panel_screen_codep.py`'s (production's r21a pooled config,
cached held-out entry-model predictions) minus the three leaky panel-select views. Arms vs the reference (u-mix v3 at
0.3, END v7 at 0.3):
  cx2k3   CX2 only: both mix weights x clip((ncov - 1) / 3, 0, 1)
  u7cx    u-mix = whole-gene v7 (instead of 3,000-gene block-zscored v3), CX2 k3
  u5cx    u-mix = whole-gene v5, CX2 k3
  r8      END = v8 (v7 with the platform-centred, standardised rsd; `v6_heldout.py --tag v8 --rsd-platform`)
  u8r8cx  u-mix = v8, END = v8, CX2 k3 (the combined proposal)
Per-target components are saved for `pooled_view_summary.py` (non-leaky / panel vs responder / per context; bar).
    python scripts/eval/panel_screen_v8.py --out <json> --components <npz> [--boot 2000]
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys
import time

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
from panel_screen_cx_lb import CONFIRM, INC, SM, SP, load_preds, pds_rows  # noqa: E402
from panel_screen_codep import view_targets  # noqa: E402
from xcontext_gate import Corpus, best_scale, unit  # noqa: E402

CLEAN_SELECT = ['kolf2026', 'telohaec_schnitzler', 'whitehead_h1', 'vcc2025_h1_full']
VIEWS = [(d, 'panel', 'select') for d in CLEAN_SELECT] + [(d, k, 'confirm') for d, k in CONFIRM]


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--components', type=Path, required=True)
    p.add_argument('--boot', type=int, default=2000)
    a = p.parse_args()
    t0 = time.time()
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    gpos_all = {g: i for i, g in enumerate(axis)}
    inc_t = np.load(INC / 'A.npz')['targets'].astype(str)
    inc_lfc = np.mean([np.load(INC / f'{x}.npz')['lfc'].astype(np.float64) for x in 'ABC'], axis=0)
    inc_row = {t: i for i, t in enumerate(inc_t)}
    rows_out, comp = [], {}
    for d, kind, regime in VIEWS:
        targets, A, B, gd = view_targets(c, d, kind, pset)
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
        agr = np.clip(np.nan_to_num(agreement(srcs, len(targets)), nan=0.0), 0.02, None)[:, None]
        if regime == 'select':
            q = share[None, :] * np.exp2(inc_lfc[[inc_row[t] for t in targets]])
            q /= q.sum(axis=1, keepdims=True)
            inc = np.log1p(TS * q) - base[None, :]
            for r, t in enumerate(targets):
                j = gpos_all.get(t)
                if j is not None:
                    inc[r, j] = 0.0
            nI = np.linalg.norm(inc, axis=1, keepdims=True)

        def u0_amp(weights, ss):
            fused, _ = fuse(ss, weights, len(targets), len(axis))
            fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
            nF = np.linalg.norm(fused, axis=1, keepdims=True)
            if regime == 'select':
                return unit(0.5 * unit(inc) + 0.5 * unit(fused)), np.where(nF > 0, nF, nI) ** 0.5 * agr
            return fused / np.maximum(nF, 1e-12), nF ** 0.5 * agr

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

        def ens(P3):
            M = np.zeros((len(targets), len(axis)))
            M[:, gd] = np.mean([unit(x) for x in P3], axis=0)
            return unit(M)
        m3 = ens(load_preds(d, f'{pre}_lam2_s012', targets))
        m5 = ens(load_preds(d, f'{pre}_v5_lam2_s012', targets))
        m7 = ens(load_preds(d, f'{pre}_v7_lam2_s012', targets))
        m8 = ens(load_preds(d, f'{pre}_v8_lam2_s012', targets))

        def mix(u, m, w):
            w = np.broadcast_to(np.asarray(w, dtype=np.float64), (len(u),))
            hs = (np.linalg.norm(m, axis=1) > 0) & (w > 0)
            out = u.copy()
            out[hs] = unit((1 - w[hs, None]) * u[hs] + w[hs, None] * m[hs])
            return out

        def final(mu, me, w=0.3):
            u0, amp = u0_amp({n: BREADTH[n] for n in names}, srcs)
            P = control_pca_smooth(mix(u0, mu, w) * amp, counts, targets, axis, 100, 0.3, 0.2)
            P[cis_mask & (P < 0)] *= 8.0
            P, _ = weak_ctrl_deflate(P, counts, targets, axis, 30, 0.8, 0.0)
            P, _ = weak_pds_transform(P, raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
            return np.linalg.norm(P, axis=1, keepdims=True) * mix(unit(P), me, w)

        allowed = c.allowed_sources(d)
        ncov = np.array([sum(t in c.rows(s) for s in allowed) for t in targets])
        ramp = 0.3 * np.clip((ncov - 1) / 3, 0.0, 1.0)
        preds = {'ref': final(m3, m7), 'cx2k3': final(m3, m7, ramp), 'u7cx': final(m7, m7, ramp),
                 'u5cx': final(m5, m7, ramp), 'r8': final(m3, m8), 'u8r8cx': final(m8, m8, ramp)}
        Qr0 = preds['ref'][:, gd].copy()
        Qr0[orow, own[orow]] = 0.0
        s_off = best_scale(Qr0, A0, B0)
        T = (A0 + B0) / 2
        den_t = np.einsum('ij,ij->i', A0, B0)
        vi = len(rows_out)
        comp[f'{vi}__den_t'] = den_t
        comp[f'{vi}__s_off'] = np.array([s_off])
        comp[f'{vi}__targets'] = np.array(targets)
        arms = {}
        for name, Pf in preds.items():
            Q = Pf[:, gd]
            Q0 = Q.copy()
            Q0[orow, own[orow]] = 0.0
            pr = pds_rows(Q[:, feat], A[:, feat], B[:, feat])
            own_t, cross_t = np.einsum('ij,ij->i', Q0, Q0), np.einsum('ij,ij->i', Q0, T)
            comp[f'{vi}__{name}__pr'], comp[f'{vi}__{name}__own'], comp[f'{vi}__{name}__cross'] = pr, own_t, cross_t
            mse = (own_t.sum() * s_off ** 2 - 2 * s_off * cross_t.sum() + den_t.sum()) / den_t.sum()
            arms[name] = {'pds': float(pr.mean()), 'mse_off_sref': float(mse)}
        for name in preds:
            if name != 'ref':
                arms[name]['dpds'] = arms[name]['pds'] - arms['ref']['pds']
                arms[name]['scaled'] = (arms[name]['dpds'] / SP
                                        - (arms[name]['mse_off_sref'] - arms['ref']['mse_off_sref']) / SM)
        label = d + ('' if kind == 'panel' else ' [resp300]')
        rows_out.append({'view': label, 'regime': regime, 'n_targets': len(targets), 'sources': names, 's_off': s_off,
                         'ncov_le3': int((ncov <= 3).sum()), 'arms': arms})
        print(f'{label}  n={len(targets)}  ({time.time() - t0:.0f}s)  ' +
              '  '.join(f"{n} {m['scaled']:+.5f}" for n, m in arms.items() if n != 'ref'), flush=True)
        a.out.write_text(json.dumps(rows_out, indent=1))
    meta = [{'view': r['view'], 'dest': d, 'kind': kind, 'regime': regime, 'n_targets': r['n_targets']}
            for r, (d, kind, regime) in zip(rows_out, VIEWS)]
    np.savez_compressed(a.components, meta=np.array(json.dumps(meta)), boot=np.array([a.boot]), **comp)
    a.out.write_text(json.dumps({'views': rows_out}, indent=1))
    print('wrote', a.out, a.components, f'({time.time() - t0:.0f}s)')


if __name__ == '__main__':
    main()
