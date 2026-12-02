"""Bill's 10-22 evening items on the pooled screen (pre-registered in the JOURNAL before any run).

Production's pooled config throughout (r21a = f22b's pooled channel): BREADTH sources minus the destination's family and
lab, incumbent lam 0.5 (select regime, as `panel_screen_lam2.py`), v3 into u at 0.3, v7 at the END at 0.3, every model
prediction from the 10-18..10-21 cache (no training). mse at the reference arm's fitted scale (10-21 repair).

  --test lb_htert  LB1 (F analog): source weight replogle_rpe1 1 -> 2 (HTERT_SOURCES; TeloHAEC is the held-out screen)
                   on held-out TeloHAEC: panel targets (select) and own top-300 responders (confirm)
  --test lb_blood  LB1 (D analog): tcell_rest / tcell_stim8hr / tcell_stim48hr 1 -> 2 on held-out K562 (GWPS panel
                   [leaky select view], GWPS top-300, VIPerturb panel); the K562 screens are the held-out family
  --test cx1       CX1: what corpus inclusion is worth for a target the corpus covers with ONE screen (what ANG and
                   DPY30 become if included): arm 'absent' zeroes the v3 and v7 rows of every target with exactly one
                   allowed corpus screen -- production's treatment of a corpus-absent target -- on all 13 views
  --test cx2       CX2: thin-coverage down-weighting of v3 / v7 on all 13 views: zero for ncov == 2, zero for ncov == 3,
                   and per-target ramps w = 0.3 x clip((ncov - 1) / k, 0, 1), k in {3, 4, 5}, for both mixes
  --test og1       OG1: the incumbent's own-gene knockdown spike, on the 7 select views (the only ones with an
                   incumbent): reference = spike KEPT (production), arm = zeroed before nI and the unit mix
                   (the earlier screens, lam2 / endw and cx1 / lb, zeroed it)

    python scripts/eval/panel_screen_cx_lb.py --test lb_htert --out <json>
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
from xcontext_gate import Corpus, best_scale, mse_at, unit  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

INC = DATA_ROOT / 'campaign/20261017/final_base8/effects'
CACHE = DATA_ROOT / 'campaign/20261018/v3_preds'
SP, SM = 0.95062 - 0.50161, 0.98807 - 0.03729          # board anchor spans (pds, mse)
SELECT = ['kolf2026', 'telohaec_schnitzler', 'whitehead_h1', 'vcc2025_h1_full',
          'orion_hct116', 'orion_hek293t', 'replogle_k562_gwps']
LEAKY = {'orion_hct116', 'orion_hek293t', 'replogle_k562_gwps'}
CONFIRM = [('orion_hct116', 'resp'), ('orion_hek293t', 'resp'), ('replogle_k562_gwps', 'resp'),
           ('telohaec_schnitzler', 'resp'), ('kolf2026', 'resp'), ('viperturb_k562_filtered', 'panel')]
TESTS = {
    'lb_htert': dict(views=[('telohaec_schnitzler', 'panel', 'select'), ('telohaec_schnitzler', 'resp', 'confirm')],
                     boost={'replogle_rpe1': 2.0}),
    'lb_blood': dict(views=[('replogle_k562_gwps', 'panel', 'select'), ('replogle_k562_gwps', 'resp', 'confirm'),
                            ('viperturb_k562_filtered', 'panel', 'confirm')],
                     boost={'tcell_rest': 2.0, 'tcell_stim8hr': 2.0, 'tcell_stim48hr': 2.0}),
    'cx1': dict(views=[(d, 'panel', 'select') for d in SELECT] + [(d, k, 'confirm') for d, k in CONFIRM], boost=None),
    'cx2': dict(views=[(d, 'panel', 'select') for d in SELECT] + [(d, k, 'confirm') for d, k in CONFIRM], boost=None),
    'og1': dict(views=[(d, 'panel', 'select') for d in SELECT], boost=None),
}
RAMP_K = (3, 4, 5)


def load_preds(d, tag, targets):
    with np.load(CACHE / f'{d}{tag}.npz') as z:
        assert list(z['targets'].astype(str)) == targets, (d, tag)
        return z['pred'].astype(np.float64)


def pds_rows(pred, A, B):
    """Per-target PDS (`xcontext_gate.pds_of` before its mean)."""
    P, T = unit(pred), unit((A + B) / 2)
    C = P @ T.T
    n = len(P)
    out = np.empty(n)
    for i in range(n):
        d = 1 - C[i]
        r = np.sum(d < d[i]) + 0.5 * (np.sum(d == d[i]) - 1)
        out[i] = 1 - r / (n - 1)
    return out


def multi_summary(rows, test):
    """Every arm minus the reference: per view, mean over views, and (cx2) target-weighted on the ncov subsets."""
    ref = next(iter(rows[0]['arms']))
    print(f'\n=== summary vs {ref} ===')
    for name in rows[0]['arms']:
        if name == ref:
            continue
        sc = []
        per = []
        for r in rows:
            b, m = r['arms'][ref], r['arms'][name]
            dp, dm = m['pds'] - b['pds'], m['mse_off_sref'] - b['mse_off_sref']
            sc.append(dp / SP - dm / SM)
            per.append(f"{r['view'].split(' ')[0][:12]}{'*' if 'resp300' in r['view'] else ''} {sc[-1]:+.4f}")
        sc = np.array(sc)
        line = (f'  {name:22s} mean scaled {sc.mean():+.5f}  views>0 {int((sc > 0).sum())}/{len(sc)}  '
                f'views<-0.002 {int((sc < -0.002).sum())}')
        if test == 'cx2':
            for key in ('ncov==2', 'ncov==3', 'ncov 2-3'):
                tot, acc = 0, 0.0
                for r in rows:
                    n = r['n_sub'].get(key, 0)
                    if n and f'pds[{key}]' in r['arms'][name]:
                        b, m = r['arms'][ref], r['arms'][name]
                        acc += n * ((m[f'pds[{key}]'] - b[f'pds[{key}]']) / SP - (m[f'mse[{key}]'] - b[f'mse[{key}]']) / SM)
                        tot += n
                line += f' | {key} (n {tot}) {acc / max(tot, 1):+.5f}'
        print(line)
        print('      ' + '  '.join(per))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--test', choices=list(TESTS), required=True)
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    spec = TESTS[a.test]
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    gpos_all = {g: i for i, g in enumerate(axis)}
    inc_t = np.load(INC / 'A.npz')['targets'].astype(str)
    inc_lfc = np.mean([np.load(INC / f'{x}.npz')['lfc'].astype(np.float64) for x in 'ABC'], axis=0)
    inc_row = {t: i for i, t in enumerate(inc_t)}
    rows = []
    for d, kind, regime in spec['views']:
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
        agr = np.clip(np.nan_to_num(agreement(srcs, len(targets)), nan=0.0), 0.02, None)[:, None]
        if regime == 'select':                      # incumbent proxy, own-gene spike zeroed (as lam2 / endw)
            assert all(t in inc_row for t in targets)
            q = share[None, :] * np.exp2(inc_lfc[[inc_row[t] for t in targets]])
            q /= q.sum(axis=1, keepdims=True)
            inc_kept = np.log1p(TS * q) - base[None, :]
            inc = inc_kept.copy()
            for r, t in enumerate(targets):
                j = gpos_all.get(t)
                if j is not None:
                    inc[r, j] = 0.0
            incs = {'zero': (inc, np.linalg.norm(inc, axis=1, keepdims=True)),
                    'keep': (inc_kept, np.linalg.norm(inc_kept, axis=1, keepdims=True))}

        def u0_amp(weights, inc_own='zero'):
            fused, _ = fuse(srcs, weights, len(targets), len(axis))
            fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
            nF = np.linalg.norm(fused, axis=1, keepdims=True)
            if regime == 'select':
                inc_, nI_ = incs[inc_own]
                return unit(0.5 * unit(inc_) + 0.5 * unit(fused)), np.where(nF > 0, nF, nI_) ** 0.5 * agr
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
        m7 = ens(load_preds(d, f'{pre}_v7_lam2_s012', targets))

        def mix(u, m, w):
            w = np.broadcast_to(np.asarray(w, dtype=np.float64), (len(u),))
            has = (np.linalg.norm(m, axis=1) > 0) & (w > 0)
            out = u.copy()
            out[has] = unit((1 - w[has, None]) * u[has] + w[has, None] * m[has])
            return out

        def final(weights, m3_, m7_, w=0.3, inc_own='zero'):
            u0, amp = u0_amp(weights, inc_own)
            P = control_pca_smooth(mix(u0, m3_, w) * amp, counts, targets, axis, 100, 0.3, 0.2)
            P[cis_mask & (P < 0)] *= 8.0
            P, _ = weak_ctrl_deflate(P, counts, targets, axis, 30, 0.8, 0.0)
            P, _ = weak_pds_transform(P, raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
            return np.linalg.norm(P, axis=1, keepdims=True) * mix(unit(P), m7_, w)

        w_ref = {n: BREADTH[n] for n in names}
        allowed = c.allowed_sources(d)
        ncov = np.array([sum(t in c.rows(s) for s in allowed) for t in targets])
        subsets = {}
        if a.test == 'og1':
            preds = {'ref (production: incumbent own gene KEPT)': final(w_ref, m3, m7, inc_own='keep'),
                     'incumbent own gene zeroed': final(w_ref, m3, m7, inc_own='zero')}
            subset = np.arange(len(targets))
        elif a.test == 'cx2':
            preds = {'ref (production r21a pooled)': final(w_ref, m3, m7)}
            for n_ in (2, 3):
                preds[f'zero ncov=={n_}'] = final(w_ref, m3, m7, w=np.where(ncov == n_, 0.0, 0.3))
                subsets[f'ncov=={n_}'] = np.flatnonzero(ncov == n_)
            for k in RAMP_K:
                preds[f'ramp k={k}'] = final(w_ref, m3, m7, w=0.3 * np.clip((ncov - 1) / k, 0.0, 1.0))
            subsets['ncov 2-3'] = np.flatnonzero((ncov == 2) | (ncov == 3))
            subset = subsets['ncov 2-3']
        else:
            preds = {'ref (production r21a pooled)': final(w_ref, m3, m7)}
            subset = np.flatnonzero(ncov == 1) if a.test == 'cx1' else np.arange(len(targets))
        if a.test in ('og1', 'cx2'):
            pass
        elif spec['boost']:
            boosted = {n: (spec['boost'].get(n, w)) for n, w in w_ref.items()}
            applied = {n: boosted[n] for n in spec['boost'] if n in boosted}
            preds[f'boost {applied}'] = final(boosted, m3, m7)
        else:
            m3a, m7a = m3.copy(), m7.copy()
            m3a[subset] = 0.0
            m7a[subset] = 0.0
            preds['absent (v3/v7 rows zeroed, 1-screen targets)'] = final(w_ref, m3a, m7a)
        ref = next(iter(preds))
        Qr = preds[ref][:, gd]
        Qr0 = Qr.copy()
        Qr0[orow, own[orow]] = 0.0
        s_off = best_scale(Qr0, A0, B0)
        arms = {}
        for name, Pf in preds.items():
            Q = Pf[:, gd]
            Q0 = Q.copy()
            Q0[orow, own[orow]] = 0.0
            pr = pds_rows(Q[:, feat], A[:, feat], B[:, feat])
            arm = {'pds': float(pr.mean()), 'mse_off_sref': mse_at(Q0, A0, B0, s_off)}
            if len(subset):
                arm['pds_subset'] = float(pr[subset].mean())
                arm['mse_off_sref_subset'] = mse_at(Q0[subset], A0[subset], B0[subset], s_off)
            for key, idx in subsets.items():
                if len(idx):
                    arm[f'pds[{key}]'] = float(pr[idx].mean())
                    arm[f'mse[{key}]'] = mse_at(Q0[idx], A0[idx], B0[idx], s_off)
            arms[name] = arm
        label = d + ('' if kind == 'panel' else ' [resp300]') + (' [LEAKY]' if regime == 'select' and d in LEAKY else '')
        rows.append({'view': label, 'regime': regime, 'n_targets': len(targets), 'n_subset': int(len(subset)),
                     'n_sub': {k: int(len(v)) for k, v in subsets.items()}, 'sources': names, 'arms': arms})
        b = arms[ref]
        print(f'\n{label}  n={len(targets)}  subset={len(subset)}  reference scale s_off {s_off:.3f}', flush=True)
        for name, m in arms.items():
            dp, dm = m['pds'] - b['pds'], m['mse_off_sref'] - b['mse_off_sref']
            line = f'   {name:52s} pds {dp:+.5f}  mse_off(sref) {dm:+.6f}  scaled {dp / SP - dm / SM:+.5f}'
            if 'pds_subset' in m and a.test == 'cx1':
                dps = m['pds_subset'] - b['pds_subset']
                dms = m['mse_off_sref_subset'] - b['mse_off_sref_subset']
                line += f' | subset pds {dps:+.5f} mse {dms:+.6f} scaled {dps / SP - dms / SM:+.5f}'
            print(line, flush=True)
        a.out.write_text(json.dumps(rows, indent=1))
    if a.test in ('cx2', 'og1'):
        multi_summary(rows, a.test)
        print('wrote', a.out)
        return
    print('\n=== summary (arm minus reference) ===')
    other = [k for k in rows[0]['arms'] if not k.startswith('ref')][0]
    sc = []
    for r in rows:
        b, m = r['arms'][next(iter(r['arms']))], r['arms'][other]
        dp, dm = m['pds'] - b['pds'], m['mse_off_sref'] - b['mse_off_sref']
        sc.append(dp / SP - dm / SM)
        extra = ''
        if a.test == 'cx1' and r['n_subset']:
            dps = m['pds_subset'] - b['pds_subset']
            dms = m['mse_off_sref_subset'] - b['mse_off_sref_subset']
            extra = f' | subset n={r["n_subset"]} scaled {dps / SP - dms / SM:+.5f}'
        print(f'   {r["view"]:40s} pds {dp:+.5f}  mse {dm:+.6f}  scaled {sc[-1]:+.5f}{extra}')
    print(f'   mean scaled over {len(rows)} views {np.mean(sc):+.5f}; views < -0.002: {int(np.sum(np.array(sc) < -0.002))}')
    if a.test == 'cx1':
        ws = [(r['n_subset'], r['arms'][other], r['arms'][next(iter(r['arms']))]) for r in rows if r['n_subset']]
        tot = sum(n for n, _, _ in ws)
        g = sum(n * ((m['pds_subset'] - b['pds_subset']) / SP - (m['mse_off_sref_subset'] - b['mse_off_sref_subset']) / SM)
                for n, m, b in ws) / max(tot, 1)
        print(f'   single-screen targets, target-weighted subset scaled (absent minus ref) {g:+.5f} over {tot} targets')
    print('wrote', a.out)


if __name__ == '__main__':
    main()
