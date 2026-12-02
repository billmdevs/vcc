"""O1 (pre-registered JOURNAL 2026-11-02 05:55Z): reliability-gated v7 END weight, per-target accounting.

The incumbent pooled channel (f23cf) mixes the v7 entry model into the FINAL pooled rows at w 0.3 (row norms kept).
This screen keeps everything as `panel_screen_endw.py` builds it (same sources, incumbent proxy, control-PCA, cis x8,
weak deflate + weak transform) with the cached leak-free v7 3-seed predictions at the END, and scores:
  ref      w 0.3 everywhere (the incumbent)
  w0.6     w 0.6 everywhere (the 10-21 sweep's best mse arm, in v7 form)
  gate     w 0.6 where rel_p < 0.3, else 0.3        (THE candidate)
  gate0.2  w 0.6 where rel_p < 0.2, else 0.3        (sensitivity only; not selectable)
  inverse  w 0.6 where rel_p >= 0.3, else 0.3       (control: the mechanism predicts it does NOT do as well)
rel_p = max over the destination's ALLOWED sources of the split-half Pearson r of the source's two halves for target
p on that source's measured genes. Because the END mix keeps each row's norm, arms differ only in direction: per-target
pds and the mse cross term are additive, so every arm's effect is reported split by rel_p as well as in aggregate.
    panel_screen_gate.py --regime select|confirm --out <json>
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
from panel_screen_endw import CACHE, CLEAN, CONFIRM, INC, LEAKY, SM, SP, load_preds  # noqa: E402
from xcontext_gate import Corpus, best_scale, unit  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

TAU, TAU_SENS, W_LO, W_HI = 0.3, 0.2, 0.3, 0.6
CORPUS_NAME = {'viperturb_k562': 'viperturb_k562_filtered'}


def pds_vec(pred, A, B):
    P, T = unit(pred), unit((A + B) / 2)
    C = P @ T.T
    n = len(P)
    out = np.empty(n)
    for i in range(n):
        d = 1 - C[i]
        r = np.sum(d < d[i]) + 0.5 * (np.sum(d == d[i]) - 1)
        out[i] = 1 - r / (n - 1)
    return out


def reliability(c, names, targets):
    """rel_p = max over sources of the split-half r of target p (source's own measured genes)."""
    rel = np.full(len(targets), np.nan)
    for n in names:
        s = CORPUS_NAME.get(n, n)
        if s not in c.screens:
            continue
        r = c.rows(s)
        mine = [t for t in targets if t in r]
        if not mine:
            continue
        g = np.flatnonzero(c.mask(s))
        A, B = c.halves(s, mine, g)
        A = A - A.mean(axis=1, keepdims=True)
        B = B - B.mean(axis=1, keepdims=True)
        num = np.einsum('ij,ij->i', A, B)
        den = np.sqrt(np.einsum('ij,ij->i', A, A) * np.einsum('ij,ij->i', B, B))
        rr = np.where(den > 0, num / np.maximum(den, 1e-30), np.nan)
        pos = {t: i for i, t in enumerate(targets)}
        for t, v in zip(mine, rr):
            i = pos[t]
            if np.isfinite(v) and (not np.isfinite(rel[i]) or v > rel[i]):
                rel[i] = v
    return np.nan_to_num(rel, nan=0.0)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--regime', choices=['select', 'confirm'], required=True)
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
        if a.regime == 'select':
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
        m3 = ens(load_preds(d, f'{pre}_lam2_s012', targets))
        m7 = ens(load_preds(d, f'{pre}_v7_lam2_s012', targets))

        def mix(u, m, w):
            w = np.broadcast_to(np.asarray(w, dtype=np.float64).reshape(-1, 1) if np.ndim(w) else w, (len(u), 1))
            has = np.linalg.norm(m, axis=1) > 0
            out = u.copy()
            out[has] = unit((1 - w[has]) * u[has] + w[has] * m[has])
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
        rel = reliability(c, names, targets)
        low, low2 = rel < TAU, rel < TAU_SENS
        arms_w = {'ref': np.full(len(targets), W_LO), 'w0.6': np.full(len(targets), W_HI),
                  'gate': np.where(low, W_HI, W_LO), 'gate0.2': np.where(low2, W_HI, W_LO),
                  'inverse': np.where(low, W_LO, W_HI)}
        preds = {k: end(P, m7, w) for k, w in arms_w.items()}
        Qr = preds['ref'][:, gd]
        Qr0 = Qr.copy()
        Qr0[orow, own[orow]] = 0.0
        s_off, s_own = best_scale(Qr0, A0, B0), best_scale(Qr, A, B)
        den_off = float(np.einsum('ij,ij->i', A0, B0).sum())
        den_own = float(np.einsum('ij,ij->i', A, B).sum())
        out = {}
        for k, v in preds.items():
            Q = v[:, gd]
            Q0 = Q.copy()
            Q0[orow, own[orow]] = 0.0
            pv = pds_vec(Q[:, feat], A[:, feat], B[:, feat])
            c_off = np.einsum('ij,ij->i', Q0, (A0 + B0) / 2)
            c_own = np.einsum('ij,ij->i', Q, (A + B) / 2)
            o_off = np.einsum('ij,ij->i', Q0, Q0)
            o_own = np.einsum('ij,ij->i', Q, Q)
            # per-target mse contribution at the reference scale (sums to mse_at - 1)
            t_off = (o_off * s_off ** 2 - 2 * s_off * c_off) / den_off
            t_own = (o_own * s_own ** 2 - 2 * s_own * c_own) / den_own
            out[k] = {'pds': float(pv.mean()), 'mse_off_sref': float(1 + t_off.sum()),
                      'mse_own_sref': float(1 + t_own.sum()),
                      'pds_t': pv.tolist(), 'mse_off_t': t_off.tolist(), 'mse_own_t': t_own.tolist()}
        n_low = int(low.sum())
        rows.append({'dest': d, 'kind': kind, 'leaky': a.regime == 'select' and d in LEAKY, 'n_targets': len(targets),
                     'n_low': n_low, 'rel': rel.tolist(), 's_off': s_off, 's_own': s_own, 'arms': out})
        b = out['ref']
        print(f"\n{d} [{kind}{', LEAKY' if rows[-1]['leaky'] else ''}] n={len(targets)} low(rel<{TAU})={n_low} "
              f"median rel {np.median(rel):.3f}", flush=True)
        for k, m in out.items():
            dp = np.array(m['pds_t']) - np.array(b['pds_t'])
            dm = np.array(m['mse_off_t']) - np.array(b['mse_off_t'])
            print(f"   {k:8s} pds {m['pds'] - b['pds']:+.4f} (low {dp[low].sum() / len(dp):+.4f} high {dp[~low].sum() / len(dp):+.4f})"
                  f"  mse_off {m['mse_off_sref'] - b['mse_off_sref']:+.5f} (low {dm[low].sum():+.5f} high {dm[~low].sum():+.5f})"
                  f"  mse_own {m['mse_own_sref'] - b['mse_own_sref']:+.5f}", flush=True)
        a.out.write_text(json.dumps(rows))
    sets = [('S (clean)', [r for r in rows if not r['leaky']]), ('ALL', rows)] if a.regime == 'select' else [('C', rows)]
    for label, sel in sets:
        print(f'\n=== {label} ({len(sel)}) vs ref (w 0.3) ===')
        for k in sel[0]['arms']:
            dp = np.array([r['arms'][k]['pds'] - r['arms']['ref']['pds'] for r in sel])
            do = np.array([r['arms'][k]['mse_off_sref'] - r['arms']['ref']['mse_off_sref'] for r in sel])
            dw = np.array([r['arms'][k]['mse_own_sref'] - r['arms']['ref']['mse_own_sref'] for r in sel])
            print(f'   {k:8s} pds up {int((dp > 0).sum())}/{len(sel)} not-down {int((dp >= 0).sum())}/{len(sel)} '
                  f'{dp.mean():+.4f} | mse_off ok {int((do <= 0).sum())}/{len(sel)} {do.mean():+.5f} | '
                  f'mse_own ok {int((dw <= 0).sum())}/{len(sel)} {dw.mean():+.5f} | scaled {dp.mean() / SP - do.mean() / SM:+.4f}')
    print('wrote', a.out)


if __name__ == '__main__':
    main()
