"""O9 (pre-registered JOURNAL 2026-11-02 07:18Z): EVIDENCE-GATED mass-gain cap on the emitted pooled profile, on top of
the cis repair (f24a); arms with alpha fixed and with alpha re-raised to restore total B as the builder would,
through production's own chain on the pooled screens' corpus destinations.

For each destination: the incumbent pooled direction P exactly as `panel_screen_gate.py` builds its reference arm
(v3 into u 0.3, v7 END 0.3) -> production's blend-stage scale s (budget = RATIO x the destination's claim_estimate) ->
qq = bulk_at(s) -> bulk lfc = log2(qq / share) with production's -inf -> 0 (as emitted) vs O5 (erased cis neighbours ->
H1 Flex profile / alpha) -> the emitter's realisation at alpha -> scored as the screens score.
    o5b_screen.py --regime select|confirm --out <json>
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
from blend_bulk_abc import TS, claim_estimate, control_pca_smooth, weak_ctrl_deflate, weak_pds_transform  # noqa: E402
from cell_eval2.metrics.delta import _across_pert_budget, _row_weights  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_combo import FAMILY  # noqa: E402
from panel_screen_v3 import BREADTH  # noqa: E402
from panel_screen_endw import CLEAN, CONFIRM, INC, LEAKY, SM, SP, load_preds  # noqa: E402
from panel_screen_gate import pds_vec  # noqa: E402
from o5_cis_replay import cis_remaining  # noqa: E402
from pooled_mass_cap import mass_cap_rows, source_max_fold, evidence_allow  # noqa: E402
from xcontext_gate import Corpus, best_scale, unit  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

RATIO, ALPHA = 0.52, 1.65
NON_H1 = {'kolf2026', 'telohaec_schnitzler'}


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
        plan = [(d, 'panel') for d in CLEAN]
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
        P = end(P, m7, 0.3)                                   # the incumbent pooled direction (v7 END 0.3)
        # ---- production's blend-stage scale and lfc conversion ----
        cols = {k: gpos_all[t] for k, t in enumerate(targets) if t in gpos_all}
        row_w = _row_weights(len(targets), len(axis), cols)
        claim = claim_estimate(counts, cols, len(targets), len(axis))

        def bulk_at(s):
            b_ = np.maximum(base[None, :] + s * P, 0.0)
            qq_ = np.expm1(b_)
            return qq_ / qq_.sum(axis=1, keepdims=True)

        def budget(s):
            return _across_pert_budget(np.log1p(TS * bulk_at(s)), cols, row_w)
        lo, hi = 0.0, 1.0
        while budget(hi) < RATIO * claim and hi < 1e4:
            hi *= 2
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if budget(mid) < RATIO * claim else (lo, mid)
        s = 0.5 * (lo + hi)
        qq = bulk_at(s)
        with np.errstate(divide='ignore', invalid='ignore'):
            lfc = np.where(share[None, :] > 0, np.log2(qq / share[None, :]), 0.0)
        erased = np.isneginf(lfc) & (share[None, :] > 0)
        lfc_bug = np.nan_to_num(lfc, nan=0.0, posinf=0.0, neginf=0.0)
        rem, _ = cis_remaining(list(targets), axis)
        change = erased & (rem < 1.0)
        lfc_o5 = np.where(change, np.log2(rem) / ALPHA, lfc_bug)
        expressed = share * 1e6 >= 5
        cis1 = neighbours(list(targets), axis, 1_000) & expressed[None, :]
        rate = float((erased & cis1).sum() / max(cis1.sum(), 1))

        CN = {'viperturb_k562': 'viperturb_k562_filtered'}
        Fmax = source_max_fold(c, sorted({CN.get(n, n) for n in names}), targets, len(axis))
        own_full = np.array([gpos_all.get(t, -1) for t in targets])

        def realise(L, alpha=ALPHA, gated=False):
            E = np.clip(alpha * L, -8, 8)
            touched = []
            if gated:
                E, touched = mass_cap_rows(E, share, 0.02, allow=evidence_allow(E, Fmax, 1.0))
                E = np.clip(E, -8, 8)
            q = share[None, :] * np.exp2(E)
            q /= q.sum(axis=1, keepdims=True)
            return np.log1p(TS * q) - base[None, :], touched

        def b_total(D):
            mu = D + base[None, :]
            dev = (mu - mu.mean(axis=0, keepdims=True)) ** 2
            ok = own_full >= 0
            dev[np.flatnonzero(ok), own_full[ok]] = 0.0
            return float(dev.sum())
        ref_pred, _ = realise(lfc_o5)
        g9, touched9 = realise(lfc_o5, gated=True)
        b_ref, b_g9 = b_total(ref_pred), b_total(g9)
        lo, hi = ALPHA, ALPHA * 3.0
        if b_g9 < b_ref * 0.999:
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if b_total(realise(lfc_o5, mid, True)[0]) < b_ref else (lo, mid)
            alpha_b = 0.5 * (lo + hi)
        else:
            alpha_b = ALPHA
        g9b, _ = realise(lfc_o5, alpha_b, True)
        preds = {'as_emitted': ref_pred, 'O5': g9, 'cap4': g9b}
        touched2, touched5 = touched9, []
        bind3 = np.zeros_like(lfc_o5, dtype=bool)
        print(f'   {d}: O9 rows touched {[targets[i] for i in touched9]} | B after O9 {b_g9 / b_ref:.3f} of reference -> '
              f'alpha {ALPHA} -> {alpha_b:.3f} to restore it', flush=True)
        # truth at the changed entries (measured genes only): mean of the two halves, in log2-ish pooled units
        ch_g = change[:, gd]
        T = (A + B) / 2
        tr = T[ch_g]
        Qr = preds['as_emitted'][:, gd]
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
            mo = (np.einsum('ij,ij->i', Q0, Q0).sum() * s_off ** 2 - 2 * s_off * np.einsum('ij,ij->i', Q0, (A0 + B0) / 2).sum() + den_off) / den_off
            mw = (np.einsum('ij,ij->i', Q, Q).sum() * s_own ** 2 - 2 * s_own * np.einsum('ij,ij->i', Q, (A + B) / 2).sum() + den_own) / den_own
            so, sw = best_scale(Q0, A0, B0), best_scale(Q, A, B)
            mo_self = (np.einsum('ij,ij->i', Q0, Q0).sum() * so ** 2 - 2 * so * np.einsum('ij,ij->i', Q0, (A0 + B0) / 2).sum() + den_off) / den_off
            t_off = (np.einsum('ij,ij->i', Q0, Q0) * s_off ** 2 - 2 * s_off * np.einsum('ij,ij->i', Q0, (A0 + B0) / 2)) / den_off
            out[k] = {'pds': float(pv.mean()), 'mse_off': float(mo), 'mse_own': float(mw), 'mse_off_ownscale': float(mo_self),
                      'pds_t': pv.tolist(), 'mse_off_t': t_off.tolist()}
        dp = np.array(out['O5']['pds_t']) - np.array(out['as_emitted']['pds_t'])
        focus = {}
        for f in ('SLC30A1', 'LTO1', 'ACLY', 'SIN3B'):
            if f in targets:
                i = targets.index(f)
                focus[f] = {k: float(out[k]['mse_off_t'][i]) for k in out}
                focus[f]['row_norm_as_emitted'] = float(np.linalg.norm(preds['as_emitted'][i, gd]))
                focus[f]['row_norm_mass2'] = float(np.linalg.norm(preds['O5'][i, gd]))
                focus[f]['truth_norm'] = float(np.linalg.norm((A[i] + B[i]) / 2))
        rows.append({'dest': d, 'kind': kind, 'n_targets': len(targets), 's': s, 'claim': claim,
                     'erase_rate_cis1_expressed': rate, 'entries_changed': int(change.sum()),
                     'entries_changed_measured': int(ch_g.sum()), 'rows_changed': int(change.any(axis=1).sum()),
                     'truth_at_changed_mean': float(tr.mean()) if tr.size else None,
                     'truth_at_changed_frac_neg': float((tr < 0).mean()) if tr.size else None,
                     'd_pds': out['O5']['pds'] - out['as_emitted']['pds'], 'pds_up_rows': int((dp > 0).sum()),
                     'pds_down_rows': int((dp < 0).sum()),
                     'd_mse_off': out['O5']['mse_off'] - out['as_emitted']['mse_off'],
                     'd_mse_own': out['O5']['mse_own'] - out['as_emitted']['mse_own'],
                     'touched_mass2': [targets[i] for i in touched2], 'touched_mass5': [targets[i] for i in touched5], 'focus': focus,
                     'd_mse_off_ownscale': out['O5']['mse_off_ownscale'] - out['as_emitted']['mse_off_ownscale'],
                     'cap4': {'d_pds': out['cap4']['pds'] - out['as_emitted']['pds'],
                              'd_mse_off': out['cap4']['mse_off'] - out['as_emitted']['mse_off'],
                              'd_mse_own': out['cap4']['mse_own'] - out['as_emitted']['mse_own']},
                     'arms': {k: {kk: vv for kk, vv in v.items() if kk not in ('pds_t', 'mse_off_t')} for k, v in out.items()}})
        r = rows[-1]
        print(f"{d} [{kind}] n={len(targets)} s={s:.2f} erase rate (expressed <1kb nbrs) {rate:.2f} | changed {r['entries_changed']} "
              f"({r['entries_changed_measured']} measured, {r['rows_changed']} rows) truth there {r['truth_at_changed_mean']} "
              f"neg {r['truth_at_changed_frac_neg']} | d pds {r['d_pds']:+.5f} (up {r['pds_up_rows']} / down {r['pds_down_rows']}) "
              f"d mse_off {r['d_mse_off']:+.6f} d mse_own {r['d_mse_own']:+.6f} | own-scale d mse_off {r['d_mse_off_ownscale']:+.6f} "
              f"| touched {r['touched_mass2']} | O9+B {json.dumps({k: round(v, 6) for k, v in r['cap4'].items()})} "
              f"| focus {json.dumps(r['focus'])}", flush=True)
        a.out.write_text(json.dumps(rows, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
