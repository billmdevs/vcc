"""Track B2: a PER-ENTRY learned fusion -- the one architecture class with no shared bottleneck.

Three Track B designs failed the same way: a shared transfer operator (15/15 contexts lose pds),
projecting the prediction onto control PCs (12/12 worse), and predicting coefficients in that
basis (13/13 worse on both members). All three impose a shared low-rank structure on the
response, and pds scores DISCRIMINATION, so anything that makes targets resemble each other wins
mse and loses more pds. That is three refutations of one idea, not three ideas.

This predicts delta for each (target, gene) ENTRY from features of that entry -- what each source
says there, how much the sources agree, how expressed the gene is in the destination, how
comparable its expression is between source and destination. It is a learned, nonlinear version
of what the hand-built fusion does by hand, and it can never collapse targets onto a shared
subspace because it never builds one.

Trained and scored leave-one-CONTEXT-out with same-family and same-lab screens excluded, against
the board's own pooled members, so the numbers compare directly to the flat-fusion baseline in
`xcontext_gate.py` (mse_raw 0.9552, pds_raw 0.8854 on responsive targets).

Honest scoring: the model is fit on half A of the TRAINING contexts only, and the held-out
context is scored with the same split-half estimator every other gate experiment uses.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import numpy as np

from vcc26 import challenge
from xcontext_gate import ANCH_MSE, ANCH_PDS, Corpus, mse_raw, pds_of, unit
from xcontext_program_activity import control_cells
from xcontext_rank_ceiling import responsive


def context_expression(c, screen, genes):
    """log1p CP-5e4 mean profile and per-gene dispersion of a context's control cells."""
    y = control_cells(screen, genes)
    if y is None:
        return None, None
    # control_cells returns a mean-centred matrix; recover the mean from the raw counts instead
    import scipy.sparse as sp
    from vcc26.atlas import ATLAS
    z = np.load(ATLAS / screen / 'controls.npz')
    x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))[:, genes]
    tot = max(float(x.sum()), 1.0)
    mean = np.log1p(np.asarray(x.sum(axis=0)).ravel() * 5e4 / tot)
    return mean, y.std(axis=0).astype(np.float64)


def build_rows(c, dest, srcs, targets, genes, expr, rng, n_genes_sample, half=None, gsel=None,
               block=()):
    """Feature matrix for (target, gene) entries of `dest`, plus the target vector if asked."""
    ns = len(srcs)
    S = np.zeros((ns, len(targets), len(genes)), dtype=np.float32)
    cov = np.zeros((ns, len(targets)), dtype=np.float32)
    for si, s in enumerate(srcs):
        if s in block:
            continue          # leaks into this training context: left as an uncovered source,
        r = c.rows(s)         # which is a pattern the model also meets at test time
        mine = [t for t in targets if t in r]
        if len(mine) < 5:
            continue
        A, B = c.halves(s, mine, genes)
        M = (A + B) / 2
        sm = c.mask(s)[genes]
        M[:, ~sm] = 0.0
        M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        M = unit(M)
        pos = {t: i for i, t in enumerate(mine)}
        for i, t in enumerate(targets):
            j = pos.get(t)
            if j is not None:
                S[si, i] = M[j]
                cov[si, i] = 1.0

    if gsel is None:
        # sampling for training; scoring passes the exact block, because rng.choice over the whole
        # range returns a PERMUTATION and would scramble the predictions back into the matrix
        gsel = rng.choice(len(genes), size=min(n_genes_sample, len(genes)), replace=False)
    ncov = cov.sum(axis=0)
    keep = ncov > 0
    ti = np.flatnonzero(keep)

    s_sub = S[:, ti][:, :, gsel]                               # (ns, nt, ng)
    c_sub = cov[:, ti]                                         # (ns, nt)
    nt, ng = len(ti), len(gsel)
    with np.errstate(invalid='ignore'):
        denom = np.maximum(c_sub.sum(axis=0), 1)[:, None]
        mean = s_sub.sum(axis=0) / denom
        sq = (s_sub ** 2).sum(axis=0) / denom
        sd = np.sqrt(np.maximum(sq - mean ** 2, 0))
        agree = np.sign(s_sub).sum(axis=0) / denom
    ex, disp = expr
    cols = [s_sub[k].reshape(-1) for k in range(ns)]
    cols += [np.repeat(c_sub[k], ng) for k in range(ns)]
    cols += [mean.reshape(-1), sd.reshape(-1), agree.reshape(-1),
             np.repeat(c_sub.sum(axis=0), ng),
             np.tile(ex[gsel], nt), np.tile(disp[gsel], nt)]
    X = np.stack(cols, axis=1).astype(np.float32)
    y = None
    if half is not None:
        y = half[np.ix_(ti, gsel)].reshape(-1).astype(np.float32)
    return X, y, ti, gsel


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--n-eval', type=int, default=300)
    p.add_argument('--n-train-targets', type=int, default=250)
    p.add_argument('--n-genes', type=int, default=1200)
    p.add_argument('--rounds', type=int, default=400)
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261011/entry_model.json')
    a = p.parse_args()
    import lightgbm as lgb
    c = Corpus(a.corpus)
    panel = set(challenge.panel())
    hosts = [s for s in c.screens if (DATA_ROOT / f'atlas/{s}/controls.npz').exists()]
    rng = np.random.default_rng(0)
    rows = []

    for dest in hosts:
        genes = np.flatnonzero(c.mask(dest))
        srcs = c.allowed_sources(dest)
        if len(srcs) < 3:
            continue
        ex_d = context_expression(c, dest, genes)
        if ex_d[0] is None:
            continue
        tg = responsive(c, dest, genes, a.n_eval)
        if len(tg) < 50:
            continue

        XS, YS = [], []
        for tr in hosts:
            if tr == dest or c.screens[tr]['family'] == c.screens[dest]['family'] \
               or c.screens[tr]['lab'] == c.screens[dest]['lab']:
                continue
            blocked = {s for s in srcs if s == tr
                       or c.screens[s]['family'] == c.screens[tr]['family']
                       or c.screens[s]['lab'] == c.screens[tr]['lab']}
            if len(blocked) >= len(srcs) - 2:
                continue                     # too little evidence left to learn from
            tgenes = np.flatnonzero(c.mask(tr))
            ex_t = context_expression(c, tr, tgenes)
            if ex_t[0] is None:
                continue
            tt = responsive(c, tr, tgenes, a.n_train_targets)
            A, _ = c.halves(tr, tt, tgenes)          # fit on half A only
            X, y, _, _ = build_rows(c, tr, srcs, tt, tgenes, ex_t, rng, a.n_genes, half=A,
                                    block=blocked)
            XS.append(X); YS.append(y)
        if not XS:
            print(f'{dest:26s} no usable training contexts', flush=True)
            continue
        X = np.concatenate(XS); y = np.concatenate(YS)
        model = lgb.train({'objective': 'regression', 'learning_rate': 0.05, 'num_leaves': 63,
                           'min_data_in_leaf': 200, 'feature_fraction': 0.8,
                           'bagging_fraction': 0.7, 'bagging_freq': 1, 'verbose': -1,
                           'num_threads': 0},
                          lgb.Dataset(X, label=y), num_boost_round=a.rounds)

        # score on every gene of the held-out context, in blocks
        A, B = c.halves(dest, tg, genes)
        e = np.einsum('ij,ij->i', A, B)
        pred = np.zeros((len(tg), len(genes)), dtype=np.float32)
        flat = np.zeros((len(tg), len(genes)))
        covn = np.zeros(len(tg))
        for s in srcs:
            r = c.rows(s); mine = [t for t in tg if t in r]
            if len(mine) < 5:
                continue
            Aa, Bb = c.halves(s, mine, genes)
            M = (Aa + Bb) / 2
            sm = c.mask(s)[genes]
            M[:, ~sm] = 0.0
            M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
            pos = {t: i for i, t in enumerate(mine)}
            for i, t in enumerate(tg):
                j = pos.get(t)
                if j is not None:
                    flat[i] += unit(M[j]); covn[i] += 1
        flat[covn > 0] /= covn[covn > 0, None]

        block = 2000
        for g0 in range(0, len(genes), block):
            gs = np.arange(g0, min(g0 + block, len(genes)))
            Xb, _, ti, _ = build_rows(c, dest, srcs, tg, genes, ex_d, None, len(gs), gsel=gs)
            pb = model.predict(Xb).reshape(len(ti), len(gs))
            pred[np.ix_(ti, gs)] = pb.astype(np.float32)

        ok = (e > 0) & (covn > 0)
        names = challenge.axis()[genes]
        feat = np.array([i for i, g in enumerate(names) if g not in panel])
        row = {'dest': dest, 'n': int(ok.sum()), 'n_train_rows': int(len(X))}
        for label, P in (('flat_fusion', flat), ('entry_model', pred.astype(np.float64)),
                         ('half_half', unit(flat) + unit(pred.astype(np.float64)))):
            m = mse_raw(P[ok], A[ok], B[ok])
            d = pds_of(P[ok][:, feat], A[ok][:, feat], B[ok][:, feat])
            row[f'{label}_mse'] = m
            row[f'{label}_pds'] = d
        rows.append(row)
        print(f'{dest:26s} n={row["n"]:4d} rows={len(X):9d} | ' + ' | '.join(
            f'{l} {row[f"{l}_mse"]:.4f}/{row[f"{l}_pds"]:.4f}'
            for l in ('flat_fusion', 'entry_model', 'half_half')), flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    print('\n=== mean over held-out contexts ===')
    print(f'{"arm":>14s} {"mse_raw":>9s} {"pds_raw":>9s} {"mse_sc":>8s} {"pds_sc":>8s} {"sum":>8s}')
    for l in ('flat_fusion', 'entry_model', 'half_half'):
        m, d = df[f'{l}_mse'].mean(), df[f'{l}_pds'].mean()
        ms = (ANCH_MSE[0] - m) / (ANCH_MSE[0] - ANCH_MSE[1])
        ds = (d - ANCH_PDS[0]) / (ANCH_PDS[1] - ANCH_PDS[0])
        print(f'{l:>14s} {m:9.4f} {d:9.4f} {ms:8.4f} {ds:8.4f} {ms + ds:8.4f}')
    a.out.write_text(json.dumps(rows, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
