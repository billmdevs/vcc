"""Does the v3 entry model still pay inside production's real pooled pipeline (BREADTH sources, with the lever)?

`xcontext_entry_model_v3.py` measured the model against BREADTH's PLAIN weighted fusion. Production does much more
to that fusion -- re-expression at the destination, SE shrinkage, amplitude nF^0.5 * agreement, control-PCA smoothing,
the cis boost, William's lever, the weak-row transform (worth +0.047 pds on-panel by itself) -- and any of it may
already capture what the model adds. This screen rebuilds production's pooled direction for each held-out destination
with production's own functions and BREADTH's source set (atlas names, siblings excluded), and mixes the model's unit
prediction into production's unit direction `u` before the amplitude is applied:

    u' = unit((1 - w) * u + w * unit(model))

which is where `blend_bulk_abc.py` would take it for A/B/C (after the incumbent blend). One arm instead mixes at the
very end, row norms kept, in case the weak transform undoes the model on the weakest rows. The model is v3 exactly as
validated (lambda 2, tau 0.1, 400 steps, leave-one-context-out training on the other contexts' own targets).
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
import torch

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from vcc26.pooled_fusion import agreement, fuse, load_source, reexpress, se_shrink  # noqa: E402
from blend_bulk_abc import TS, control_pca_smooth, weak_ctrl_deflate, weak_pds_transform  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_combo import FAMILY, PROD  # noqa: E402
from xcontext_entry_model_v2 import expr_profile, features, standardise  # noqa: E402
from xcontext_entry_model_v3 import build_training, predict_full, train  # noqa: E402
from xcontext_gate import Corpus, mse_raw, pds_of, unit  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

# BREADTH = production's 8 + the final pipeline's extra sources (the last four cover no panel target)
BREADTH = dict(PROD, whitehead_h1=1, vcc2025_h1_full=2, telohaec_schnitzler=1, replogle_rpe1=1,
               replogle_k562_essential=1, nadig_jurkat=1, nadig_hepg2=1)
DESTS = ['orion_hct116', 'orion_hek293t', 'replogle_k562_gwps', 'telohaec_schnitzler', 'kolf2026']


def model_predictions(c, dest, tg, genes, hosts, lam, tau, steps, seeds, dev, n_train_targets=200, v4=False):
    """(n_seeds, n_targets, n_genes) held-out predictions; rows no source covers stay 0."""
    srcs = c.allowed_sources(dest)
    ex_d = expr_profile(dest, genes)
    src_expr = {s: expr_profile(s, genes) for s in srcs}
    blocks = build_training(c, dest, srcs, hosts, n_train_targets, 4000, np.random.default_rng(0), dev, v4=v4)
    if v4:
        models = []
        for seed in seeds:
            m = train(blocks, blocks[0][1].shape[-1], lam, tau, steps, 64, 1e-3, dev, seed)
            m.eval()
            models.append(m)
        del blocks
        torch.cuda.empty_cache()
        zero = np.isin(challenge.axis()[genes], list(challenge.panel()))
        out = predict_full(c, dest, srcs, tg, genes, ex_d, src_expr, models, dev, zero_genes=zero)
        del models
        torch.cuda.empty_cache()
        return out.astype(np.float64), len(srcs)
    Xd, stats = [], None
    for g0 in range(0, len(genes), 3000):
        gs = np.arange(g0, min(g0 + 3000, len(genes)))
        Xb, ti = features(c, dest, srcs, tg, genes[gs], ex_d[gs],
                          {k: (v[gs] if v is not None else None) for k, v in src_expr.items()})
        Xb, stats = standardise(Xb, stats)
        Xd.append((gs, ti, Xb))
    out = np.zeros((len(seeds), len(tg), len(genes)))
    for k, seed in enumerate(seeds):
        model = train(blocks, blocks[0][1].shape[-1], lam, tau, steps, 64, 1e-3, dev, seed)
        model.eval()
        with torch.no_grad():
            for gs, ti, Xb in Xd:
                out[k][np.ix_(ti, gs)] = model(torch.from_numpy(Xb).to(dev)).cpu().numpy().reshape(len(ti), len(gs))
        del model
    del blocks
    torch.cuda.empty_cache()
    return out, len(srcs)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--dests', default=','.join(DESTS))
    p.add_argument('--lam', type=float, default=2.0)
    p.add_argument('--tau', type=float, default=0.1)
    p.add_argument('--steps', type=int, default=400)
    p.add_argument('--seeds', default='0,1,2')
    p.add_argument('--n-train-targets', type=int, default=200)
    p.add_argument('--v4', action='store_true', help='10-18 review fixes: whole-gene features, both-half truth, '
                                                     'panel targets in training, perturbed genes masked')
    p.add_argument('--v5', action='store_true', help='`xcontext_entry_model_v5.py`: context- and noise-aware '
                                                     'features, scorer-aligned losses (caches 400x3 and 1000x5)')
    p.add_argument('--targets', choices=['panel', 'responsive'], default='panel',
                   help="'responsive': the destination's own top responders -- the board's strong-response mse regime, "
                        "which the near-inert panel targets of these screens never reach")
    p.add_argument('--n-responsive', type=int, default=300)
    p.add_argument('--arms', choices=['direction', 'amplitude', 'rows', 'stack'], default='direction',
                   help="'amplitude': the model's own row norms (predicted energy) as the amplitude, alone or mixed")
    p.add_argument('--amp-w', type=float, default=0.3, help='direction mix used by the amplitude arms')
    p.add_argument('--official-mse', action='store_true',
                   help="mse with each row's OWN gene dropped, as the board's expr_mse_unbiased_capped_norm does "
                        "(cell-eval2 #172); pds already drops every panel gene")
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261018/panel_screen_v3.json')
    a = p.parse_args()
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    hosts = [s for s in c.screens if (ATLAS / s / 'controls.npz').exists() and expr_profile(s, np.arange(10)) is not None]
    seeds = [int(x) for x in a.seeds.split(',')]
    rows = []
    for d in a.dests.split(','):
        t0 = time.time()
        gd = np.flatnonzero(c.mask(d))
        if a.targets == 'panel':
            cand = [t for t in c.rows(d) if t in pset]
        else:
            cand = responsive(c, d, gd, a.n_responsive)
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
        u0 = fused / np.maximum(nF, 1e-12)
        amp = nF ** 0.5 * np.clip(np.nan_to_num(agreement(srcs, len(targets)), nan=0.0), 0.02, None)[:, None]
        cis_mask = neighbours(targets, axis, 10_000)
        drop = pset | set(targets)                          # the scorer removes the perturbed genes
        feat = np.array([i for i, gname in enumerate(axis[gd]) if gname not in drop])
        gpos = {gname: i for i, gname in enumerate(axis[gd])}
        own = np.array([gpos.get(t, -1) for t in targets])
        orow = np.flatnonzero(own >= 0)
        A0, B0 = A.copy(), B.copy()
        A0[orow, own[orow]] = 0.0
        B0[orow, own[orow]] = 0.0

        def mse_of(Q):
            if not a.official_mse:
                return mse_raw(Q, A, B)
            Q = Q.copy()
            Q[orow, own[orow]] = 0.0
            return mse_raw(Q, A0, B0)

        tag = '' if a.targets == 'panel' else f'_resp{a.n_responsive}'
        tag += '' if a.steps == 400 else f'_steps{a.steps}'
        tag += '' if a.n_train_targets == 200 else f'_tt{a.n_train_targets}'
        tag += '_v4' if a.v4 else ''
        tag += '_v5' if a.v5 else ''
        cache = a.out.parent / 'v3_preds' / f'{d}{tag}_lam{a.lam:g}_s{a.seeds.replace(",", "")}.npz'
        if cache.exists():
            with np.load(cache) as f:
                Pm, n_model_src = f['pred'], int(f['n_sources'])
                assert list(f['targets'].astype(str)) == targets
        elif a.v5:
            import xcontext_entry_model_v5 as v5
            configs = [(400, (0, 1, 2)), (1000, (0, 1, 2, 3, 4))]
            got, n_model_src = v5.heldout_predictions(c, d, targets, gd, hosts, configs, dev, a.lam, a.tau,
                                                      a.n_train_targets)
            for (st, sd), P_ in got.items():
                t_ = ('' if a.targets == 'panel' else f'_resp{a.n_responsive}') + ('' if st == 400 else f'_steps{st}')
                t_ += '' if a.n_train_targets == 200 else f'_tt{a.n_train_targets}'
                f_ = a.out.parent / 'v3_preds' / f'{d}{t_}_v5_lam{a.lam:g}_s{"".join(map(str, sd))}.npz'
                f_.parent.mkdir(parents=True, exist_ok=True)
                np.savez_compressed(f_, pred=P_.astype(np.float32), targets=np.array(targets), n_sources=n_model_src)
            Pm = got[(a.steps, tuple(seeds))]
        else:
            Pm, n_model_src = model_predictions(c, d, targets, gd, hosts, a.lam, a.tau, a.steps, seeds, dev,
                                                a.n_train_targets, a.v4)
            cache.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(cache, pred=Pm.astype(np.float32), targets=np.array(targets), n_sources=n_model_src)
        M = np.zeros((len(seeds) + 1, len(targets), len(axis)))
        for k in range(len(seeds)):
            M[k][:, gd] = Pm[k]
        M[-1][:, gd] = unit(Pm).mean(axis=0)              # seed ensemble of unit predictions
        Mu = unit(M)

        def pipeline(u, lever=True, amp=amp):
            P = control_pca_smooth(u * amp, counts, targets, axis, 100, 0.3, 0.2)
            P[cis_mask & (P < 0)] *= 8.0
            if lever:
                P, _ = weak_ctrl_deflate(P, counts, targets, axis, 30, 0.8, 0.0)
            P, _ = weak_pds_transform(P, raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
            return P

        def mix(u, m, w):
            has = np.linalg.norm(m, axis=1) > 0
            out = u.copy()
            out[has] = unit((1 - w) * u[has] + w * m[has])
            return out

        if a.arms == 'stack':
            # on top of the 10-19 best (v3 ensemble into u at 0.3): v5's ensemble into u, v5's end mix, or both.
            # Needs both caches (v3 and v5, same targets); this run's own model (`--v5`) is v5.
            c3 = a.out.parent / 'v3_preds' / f'{d}{tag.replace("_v5", "")}_lam{a.lam:g}_s{a.seeds.replace(",", "")}.npz'
            with np.load(c3) as f:
                P3 = f['pred'].astype(np.float64)
                assert list(f['targets'].astype(str)) == targets
            M3 = np.zeros((len(targets), len(axis)))
            M3[:, gd] = unit(P3).mean(axis=0)
            U3, U5 = unit(M3), Mu[-1]

            def end(P, m, w=0.3):
                n_ = np.linalg.norm(P, axis=1, keepdims=True)
                return n_ * mix(unit(P), m, w)
            P3u = pipeline(mix(u0, U3, 0.3))
            P5u = pipeline(mix(u0, U5, 0.3))
            arms = {'BREADTH+lever': pipeline(u0),
                    'v3u (10-19 best)': P3u,
                    'v3u + v5end': end(P3u, U5),
                    'v5u': P5u,
                    'v5u + v5end': end(P5u, U5),
                    'v5end': end(pipeline(u0), U5)}
        elif a.arms == 'rows':
            # mix only into the weakest rows by production's amplitude (where pds is decided and the weak transform
            # acts), leaving the strong rows -- which carry the mse energy -- exactly as production builds them
            weak = amp[:, 0] <= np.quantile(amp[:, 0], 0.8)

            def mix_rows(w, sel):
                out = mix(u0, Mu[-1], w)
                out[~sel] = u0[~sel]
                return out
            arms = {'BREADTH+lever': pipeline(u0),
                    'ens3 w0.3 all rows': pipeline(mix(u0, Mu[-1], 0.3)),
                    'ens3 w0.3 weak80': pipeline(mix_rows(0.3, weak)),
                    'ens3 w0.5 weak80': pipeline(mix_rows(0.5, weak)),
                    'ens3 w0.3 strong20': pipeline(mix_rows(0.3, ~weak))}
        elif a.arms == 'direction':
            arms = {'BREADTH (no lever)': pipeline(u0, lever=False), 'BREADTH+lever': pipeline(u0)}
            for w in (0.15, 0.3, 0.5):
                arms[f'+model@u w{w:g}'] = pipeline(mix(u0, Mu[0], w))
            arms['+ens3@u w0.3'] = pipeline(mix(u0, Mu[-1], 0.3))
            Pl = arms['BREADTH+lever']
            nl = np.linalg.norm(Pl, axis=1, keepdims=True)
            arms['+model@end w0.3'] = nl * mix(unit(Pl), Mu[0], 0.3)
            arms['+ens3@end w0.3'] = nl * mix(unit(Pl), Mu[-1], 0.3)
        else:
            # the model's predicted energy per target (mean raw norm over seeds), on production's total amplitude
            nm = np.linalg.norm(Pm, axis=2).mean(axis=0)[:, None]
            has = nm[:, 0] > 0
            am = np.where(has[:, None], nm * amp[has].sum() / max(nm[has].sum(), 1e-12), amp)
            ag = np.sqrt(amp * am)
            ue = mix(u0, Mu[-1], a.amp_w)
            arms = {'BREADTH+lever': pipeline(u0),
                    f'+ens3@u w{a.amp_w:g}': pipeline(ue),
                    'amp=model': pipeline(u0, amp=am),
                    'amp=geo': pipeline(u0, amp=ag),
                    f'+ens3 w{a.amp_w:g} amp=model': pipeline(ue, amp=am),
                    f'+ens3 w{a.amp_w:g} amp=geo': pipeline(ue, amp=ag)}
        res = {'dest': d, 'n_targets': len(targets), 'sources': names, 'model_sources': n_model_src, 'arms': {}}
        for name, P in arms.items():
            Q = P[:, gd]
            res['arms'][name] = {'mse': mse_of(Q), 'pds': pds_of(Q[:, feat], A[:, feat], B[:, feat])}
        Q = M[0][:, gd]
        res['arms']['model alone'] = {'mse': mse_of(Q), 'pds': pds_of(Q[:, feat], A[:, feat], B[:, feat])}
        rows.append(res)
        b = res['arms']['BREADTH+lever']
        print(f'\n{d} (n={len(targets)}; {len(names)} pooled sources; {time.time() - t0:.0f}s)', flush=True)
        for name, m in res['arms'].items():
            print(f'   {name:20s} pds {m["pds"]:.4f} ({m["pds"] - b["pds"]:+.4f})   mse {m["mse"]:.4f} '
                  f'({m["mse"] - b["mse"]:+.4f})', flush=True)
        a.out.write_text(json.dumps(rows, indent=1))
    print('\n=== vs BREADTH+lever ===')
    for name in [n for n in rows[0]['arms'] if n != 'BREADTH+lever']:
        dp = np.array([r['arms'][name]['pds'] - r['arms']['BREADTH+lever']['pds'] for r in rows])
        dm = np.array([r['arms'][name]['mse'] - r['arms']['BREADTH+lever']['mse'] for r in rows])
        gain = dp.mean() / (0.95062 - 0.50161) - dm.mean() / (0.98807 - 0.03729)
        print(f'   {name:20s} pds up {int((dp > 0).sum())}/{len(rows)} mean {dp.mean():+.4f} | mse not raised '
              f'{int((dm <= 0).sum())}/{len(rows)} mean {dm.mean():+.5f} | scaled pds+mse {gain:+.4f}')
    print('wrote', a.out)


if __name__ == '__main__':
    main()
