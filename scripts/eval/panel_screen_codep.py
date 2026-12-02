"""Bill's 10-31 item 6 on the unclamped 13-view pooled screen (pre-registered JOURNAL 10-31 14:44).

Views, sources, models and the reference arm are `panel_screen_cx_lb.py`'s (production's r21a pooled config, cached
held-out v3 / v7). Single-change arms vs the reference:
  codep50 / codep75  DepMap co-dependency denoising of EVERY BREADTH source before fuse(): for each target a source
                     covers, the sim^2-weighted mean over the source's FULL perturbation matrix (all usable targets,
                     centred; DepMap embedding of functional_prior, sim clamped >= 0) is blended with the target's own
                     estimate at own weight 0.5 / 0.75 after RMS matching (vcc26.pooled.blend), re-expressed to the
                     destination like the source, own gene zeroed. Agreement and the weak-pds votes use the original
                     sources, so only the fused direction changes.
  cx2k3              CX2: v3 / v7 mix weights x clip((ncov - 1) / 3, 0, 1)
  weakfam            weak_pds_transform with one vote per family
Per view: pds, mse_off_sref (mse at the reference arm's fitted scale), scaled = dpds / SP - dmse / SM, and a per-target
paired bootstrap CI; summary: mean over views with a bootstrap CI (targets resampled within every view).
    python scripts/eval/panel_screen_codep.py --out <json> [--boot 2000] [--save-components <npz>]
`--save-components` (10-31 17:04, Bill's item 5) also writes every view's per-target components (pds rows, own / cross
terms, the reference's den and s_off) so summaries over any view subset can be rebuilt exactly
(`scripts/eval/pooled_view_summary.py`); nothing else changes.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from vcc26.pooled_fusion import _delta, agreement, fuse, load_source, reexpress, se_shrink, TS as PTS  # noqa: E402
from blend_bulk_abc import TS, control_pca_smooth, weak_ctrl_deflate, weak_pds_transform  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_combo import FAMILY  # noqa: E402
from panel_screen_v3 import BREADTH  # noqa: E402
from panel_screen_cx_lb import CONFIRM, INC, LEAKY, SELECT, SM, SP, load_preds, pds_rows  # noqa: E402
from xcontext_gate import Corpus, best_scale, unit  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

DEPMAP_MODEL = DATA_ROOT / 'campaign/20260911/functional_prior/model.npz'
VIEWS = [(d, 'panel', 'select') for d in SELECT] + [(d, k, 'confirm') for d, k in CONFIRM]
OWN_W = {'codep50': 0.5, 'codep75': 0.75}


def full_matrix(name, axis, chunk=2048):
    """Every usable target of `name`: centred pooled-space effects (both halves), unmeasured genes and each target's own
    gene zeroed -- load_source's `d` for the whole screen, float32, built in chunks."""
    root = ATLAS / name
    sums = np.load(root / 'sums.npy', mmap_mode='r')
    table = pd.read_csv(root / 'targets.csv')
    names = table.target.astype(str).to_numpy()
    measured = np.load(root / 'measured.npy').astype(bool)
    cells = (table.cells_a + table.cells_b).to_numpy()
    umis = (table.umi_a + table.umi_b).to_numpy().astype(np.float64)
    k = int(np.flatnonzero(names == 'non-targeting')[0])
    control = np.asarray(sums[0, k], dtype=np.float64) + np.asarray(sums[1, k], dtype=np.float64)
    control /= control.sum()
    idx = np.flatnonzero((cells >= 20) & (names != 'non-targeting'))
    D = np.zeros((len(idx), len(axis)), dtype=np.float32)
    total = np.zeros(len(axis))
    for s in range(0, len(idx), chunk):
        b = idx[s:s + chunk]
        both = np.asarray(sums[0, b], dtype=np.float64) + np.asarray(sums[1, b], dtype=np.float64)
        dd = _delta(both, umis[b], control, 1e5)
        total += dd.sum(axis=0)
        D[s:s + len(b)] = dd.astype(np.float32)
    D -= (total / max(len(idx), 1)).astype(np.float32)[None, :]
    D[:, ~measured] = 0.0
    gi = {g: i for i, g in enumerate(axis)}
    for r, t in enumerate(names[idx]):
        j = gi.get(t)
        if j is not None:
            D[r, j] = 0.0
    return names[idx], D


def pooled_for(union, src_targets, D, emb_index, E, dev, axis):
    """sim^2-weighted mean of D's rows for each union target (sim = DepMap cosine clamped >= 0); own gene zeroed."""
    ur = np.array([emb_index.get(t, -1) for t in union])
    sr = np.array([emb_index.get(t, -1) for t in src_targets])
    hu, hs = ur >= 0, sr >= 0
    out = np.zeros((len(union), D.shape[1]), dtype=np.float32)
    have = np.zeros(len(union), dtype=bool)
    if not hu.any() or not hs.any():
        return out, have
    A = E[torch.as_tensor(ur[hu], device=dev)]
    B = E[torch.as_tensor(sr[hs], device=dev)]
    W = (A @ B.T).clamp_min(0.0).pow(2.0)
    den = W.sum(dim=1, keepdim=True)
    Dt = torch.as_tensor(D[hs], device=dev)
    P = (W @ Dt) / den.clamp_min(1e-9)
    out[hu] = P.cpu().numpy()
    have[hu] = (den[:, 0] > 0).cpu().numpy()
    del A, B, W, Dt, P
    if dev == 'cuda':
        torch.cuda.empty_cache()
    gi = {g: i for i, g in enumerate(axis)}
    for r, t in enumerate(union):
        j = gi.get(t)
        if j is not None:
            out[r, j] = 0.0
    return out, have


def rms(x):
    return float(np.sqrt(np.maximum((x.astype(np.float64) ** 2).sum(axis=1).mean(), 1e-30)))


def denoised(s, pooled_rows, have_rows, dest_share, w_own):
    """`s` with its covered rows replaced by vcc26.pooled.blend(own, pooled re-expressed, w_own)."""
    s_src = PTS * s.control / (1.0 + PTS * s.control)
    s_dst = PTS * dest_share / (1.0 + PTS * dest_share)
    ratio = np.minimum(np.divide(s_dst, s_src, out=np.zeros_like(s_dst), where=s_src > 0), 1.0)
    p = pooled_rows.astype(np.float64) * ratio[None, :]
    p[:, ~s.measured] = 0.0
    base = s.d.astype(np.float64)
    b, q = rms(base), rms(p[have_rows]) if have_rows.any() else 0.0
    out = type(s)(**{k: getattr(s, k) for k in s.__dataclass_fields__})
    if b <= 0 or q <= 0:
        return out
    mixed = w_own * (base / b) + (1.0 - w_own) * (p / q)
    mixed *= b
    d = base.copy()
    d[have_rows] = mixed[have_rows]
    d[:, ~s.measured] = 0.0
    out.d = d.astype(np.float32)
    return out


def view_targets(c, d, kind, pset):
    gd = np.flatnonzero(c.mask(d))
    cand = [t for t in c.rows(d) if t in pset] if kind == 'panel' else responsive(c, d, gd, 300)
    A, B = c.halves(d, cand, gd)
    e = np.einsum('ij,ij->i', A, B)
    return [t for t, ok in zip(cand, e > 0) if ok], A[e > 0], B[e > 0], gd


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--boot', type=int, default=2000)
    p.add_argument('--save-components', type=Path, default=None)
    a = p.parse_args()
    comp = {}
    t0 = time.time()
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    gpos_all = {g: i for i, g in enumerate(axis)}
    inc_t = np.load(INC / 'A.npz')['targets'].astype(str)
    inc_lfc = np.mean([np.load(INC / f'{x}.npz')['lfc'].astype(np.float64) for x in 'ABC'], axis=0)
    inc_row = {t: i for i, t in enumerate(inc_t)}
    vt = {(d, kind): view_targets(c, d, kind, pset) for d, kind, _ in VIEWS}
    union = sorted({t for v in vt.values() for t in v[0]})
    upos = {t: i for i, t in enumerate(union)}
    with np.load(DEPMAP_MODEL) as f:
        enames, emb = f['genes'].astype(str), f['embedding'].astype(np.float32)
    emb_index = {g: i for i, g in enumerate(enames)}
    E = torch.as_tensor(emb, device=dev)
    pooled, have = {}, {}
    for n in BREADTH:
        st, D = full_matrix(n, axis)
        pooled[n], have[n] = pooled_for(union, st, D, emb_index, E, dev, axis)
        print(f'  pooled {n}: {len(st)} targets, union rows with a pooled estimate {int(have[n].sum())}/{len(union)} '
              f'({time.time() - t0:.0f}s)', flush=True)
        del D
    del E
    rng = np.random.default_rng(1031)
    rows_out = []
    view_boot = []
    for d, kind, regime in VIEWS:
        targets, A, B, gd = vt[(d, kind)]
        z = np.load(ATLAS / d / 'controls.npz')
        counts = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
        share = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
        share /= share.sum()
        base = np.log1p(TS * share)
        fam, lab = c.screens[d]['family'], c.screens[d]['lab']
        names = [n for n in BREADTH
                 if n != d and (c.screens[n]['family'] if n in c.screens else FAMILY[n][0]) != fam
                 and (c.screens[n]['lab'] if n in c.screens else FAMILY[n][1]) != lab]
        families = {n: (c.screens[n]['family'] if n in c.screens else FAMILY[n][0]) for n in names}
        raw = [load_source(n, targets, axis, center=True) for n in names]
        srcs = [se_shrink(reexpress(s, share, 'sens'), 1.5) for s in raw]
        agr = np.clip(np.nan_to_num(agreement(srcs, len(targets)), nan=0.0), 0.02, None)[:, None]
        rows_u = np.array([upos[t] for t in targets])
        src_sets = {'orig': srcs}
        for arm, w in OWN_W.items():
            src_sets[arm] = [denoised(s, pooled[n][rows_u][s.rows], have[n][rows_u][s.rows], share, w)
                             for n, s in zip(names, srcs)]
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
        m7 = ens(load_preds(d, f'{pre}_v7_lam2_s012', targets))

        def mix(u, m, w):
            w = np.broadcast_to(np.asarray(w, dtype=np.float64), (len(u),))
            hs = (np.linalg.norm(m, axis=1) > 0) & (w > 0)
            out = u.copy()
            out[hs] = unit((1 - w[hs, None]) * u[hs] + w[hs, None] * m[hs])
            return out

        def final(ss, w=0.3, fams=None):
            u0, amp = u0_amp({n: BREADTH[n] for n in names}, ss)
            P = control_pca_smooth(mix(u0, m3, w) * amp, counts, targets, axis, 100, 0.3, 0.2)
            P[cis_mask & (P < 0)] *= 8.0
            P, _ = weak_ctrl_deflate(P, counts, targets, axis, 30, 0.8, 0.0)
            P, _ = weak_pds_transform(P, raw, targets, axis, share, 0.8, 0.5, 300, 1.0, families=fams)
            return np.linalg.norm(P, axis=1, keepdims=True) * mix(unit(P), m7, w)

        allowed = c.allowed_sources(d)
        ncov = np.array([sum(t in c.rows(s) for s in allowed) for t in targets])
        preds = {'ref (production r21a pooled)': final(srcs),
                 'codep50': final(src_sets['codep50']),
                 'codep75': final(src_sets['codep75']),
                 'cx2k3': final(srcs, w=0.3 * np.clip((ncov - 1) / 3, 0.0, 1.0)),
                 'weakfam': final(srcs, fams=families)}
        ref = next(iter(preds))
        Qr0 = preds[ref][:, gd].copy()
        Qr0[orow, own[orow]] = 0.0
        s_off = best_scale(Qr0, A0, B0)
        T = (A0 + B0) / 2
        den_t = np.einsum('ij,ij->i', A0, B0)
        per = {}
        arms = {}
        for name, Pf in preds.items():
            Q = Pf[:, gd]
            Q0 = Q.copy()
            Q0[orow, own[orow]] = 0.0
            pr = pds_rows(Q[:, feat], A[:, feat], B[:, feat])
            own_t, cross_t = np.einsum('ij,ij->i', Q0, Q0), np.einsum('ij,ij->i', Q0, T)
            per[name] = (pr, own_t, cross_t)
            mse = (own_t.sum() * s_off ** 2 - 2 * s_off * cross_t.sum() + den_t.sum()) / den_t.sum()
            arms[name] = {'pds': float(pr.mean()), 'mse_off_sref': float(mse)}
        n = len(targets)
        idx = [rng.integers(0, n, n) for _ in range(a.boot)]

        def scaled_diff(name, ii):
            pr1, o1, c1 = (x[ii] for x in per[name])
            pr0, o0, c0 = (x[ii] for x in per[ref])
            dt = den_t[ii].sum()
            m1 = (o1.sum() * s_off ** 2 - 2 * s_off * c1.sum() + dt) / dt
            m0 = (o0.sum() * s_off ** 2 - 2 * s_off * c0.sum() + dt) / dt
            return (pr1.mean() - pr0.mean()) / SP - (m1 - m0) / SM, pr1.mean() - pr0.mean(), m1 - m0
        if a.save_components is not None:
            vi = len(rows_out)
            comp[f'{vi}__den_t'] = den_t
            comp[f'{vi}__s_off'] = np.array([s_off])
            comp[f'{vi}__targets'] = np.array(targets)
            for name, (pr_, o_, c_) in per.items():
                key = 'ref' if name == ref else name
                comp[f'{vi}__{key}__pr'], comp[f'{vi}__{key}__own'], comp[f'{vi}__{key}__cross'] = pr_, o_, c_
        vb = {}
        for name in preds:
            if name == ref:
                continue
            full = scaled_diff(name, np.arange(n))
            draws = np.array([scaled_diff(name, ii) for ii in idx])
            arms[name].update({'scaled': float(full[0]), 'dpds': float(full[1]), 'dmse': float(full[2]),
                               'scaled_ci': [float(np.quantile(draws[:, 0], .025)), float(np.quantile(draws[:, 0], .975))],
                               'dpds_ci': [float(np.quantile(draws[:, 1], .025)), float(np.quantile(draws[:, 1], .975))]})
            vb[name] = draws[:, 0]
        view_boot.append(vb)
        label = d + ('' if kind == 'panel' else ' [resp300]') + (' [LEAKY]' if regime == 'select' and d in LEAKY else '')
        rows_out.append({'view': label, 'regime': regime, 'n_targets': n, 'sources': names, 's_off': s_off, 'arms': arms})
        print(f'\n{label}  n={n}  s_off {s_off:.3f}  ({time.time() - t0:.0f}s)', flush=True)
        for name, m in arms.items():
            if name == ref:
                continue
            print(f"   {name:10s} pds {m['dpds']:+.5f} {np.round(m['dpds_ci'], 5).tolist()}  mse {m['dmse']:+.6f}  "
                  f"scaled {m['scaled']:+.5f} {np.round(m['scaled_ci'], 5).tolist()}", flush=True)
        a.out.write_text(json.dumps(rows_out, indent=1))
    print('\n=== summary vs ref (mean over 13 views; CI = targets resampled within every view) ===')
    summary = {}
    for name in [k for k in rows_out[0]['arms'] if not k.startswith('ref')]:
        sc = np.array([r['arms'][name]['scaled'] for r in rows_out])
        dp = np.array([r['arms'][name]['dpds'] for r in rows_out])
        draws = np.mean([vb[name] for vb in view_boot], axis=0)
        summary[name] = {'mean_scaled': float(sc.mean()), 'ci': [float(np.quantile(draws, .025)), float(np.quantile(draws, .975))],
                         'views_gt0': int((sc > 0).sum()), 'views_lt_m0002': int((sc < -0.002).sum()),
                         'mean_dpds': float(dp.mean())}
        print(f"  {name:10s} mean scaled {sc.mean():+.5f} CI [{summary[name]['ci'][0]:+.5f}, {summary[name]['ci'][1]:+.5f}]  "
              f"views>0 {summary[name]['views_gt0']}/13  views<-0.002 {summary[name]['views_lt_m0002']}  mean dpds {dp.mean():+.5f}")
    a.out.write_text(json.dumps({'views': rows_out, 'summary': summary}, indent=1))
    if a.save_components is not None:
        meta = [{'view': r['view'], 'dest': d, 'kind': kind, 'regime': regime, 'n_targets': r['n_targets']}
                for r, (d, kind, regime) in zip(rows_out, VIEWS)]
        np.savez_compressed(a.save_components, meta=np.array(json.dumps(meta)), boot=np.array([a.boot]), **comp)
    print('wrote', a.out, f'({time.time() - t0:.0f}s)')


if __name__ == '__main__':
    main()
