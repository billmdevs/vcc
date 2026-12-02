"""Does conditioning l1opt's sign confidence on cross-source agreement lower nmae? (review #6 point C, 10-19)

`percell_finish.l1opt` sets each per-cell fold change to the L1-optimal size given p = P(sign right | DE), read from the
|c| decile alone. The proposal: read p from |c| decile x cross-source consensus -- the number of public sources whose
own split-half z agrees with our sign at |z| > 2, minus those that disagree -- so entries the sources back get a
larger quantile and contested ones a smaller one.

H1 fixture, official nmae arithmetic (as `l1opt_rowdecile_check.py`): sources are every corpus screen except the H1
family; z from each source's split halves with the `se_shrink` noise model; calibration on one half of the targets,
nmae on the other, both ways round. Only magnitudes move (signs, calls, order are production's).
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import sys

import numpy as np
import polars as pl

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from percell_finish import H1_HEAD  # noqa: E402
from xcontext_entry_model_v5 import source_profile  # noqa: E402
from xcontext_gate import Corpus  # noqa: E402

REAL = DATA_ROOT / 'campaign/20261006/cclamp_h1/arms/x20_a12-49935e9f5d77/score/de_real.parquet'
DEST = 'vcc2025_h1_full'
NB = 10


def main():
    c = Corpus(DATA_ROOT / 'corpus_xctx')
    head = np.load(H1_HEAD)
    targets, hgenes = head['targets'].astype(str), head['genes'].astype(str)
    Cm = head['lfc'].astype(np.float64)
    axis = challenge.axis()
    apos = {g: i for i, g in enumerate(axis)}
    hcols = np.array([i for i, g in enumerate(hgenes) if g in apos])       # head columns on the challenge axis
    acols = np.array([apos[hgenes[i]] for i in hcols])
    srcs = c.allowed_sources(DEST)
    agree = np.zeros(Cm.shape)
    oppose = np.zeros(Cm.shape)
    zsum = np.zeros(Cm.shape)                 # Stouffer: sum of sign-aligned clipped z over covering sources
    ncov = np.zeros(Cm.shape)
    zk = {}                                   # the two K562 screens, for same-direction stability
    for s in srcs:
        r = c.rows(s)
        mine = [t for t in targets if t in r]
        if len(mine) < 5:
            continue
        A, B = c.halves(s, mine, acols)
        sm = c.mask(s)[acols]
        M = (A + B) / 2
        M[:, ~sm] = 0.0
        M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        D = A - B
        D[:, ~sm] = 0.0
        _, cells = source_profile(s)
        n_t = np.array([cells.get(t, np.nan) for t in mine])
        nbar = np.nanmean(n_t) if np.isfinite(n_t).any() else 1.0
        n_t = np.where(np.isfinite(n_t) & (n_t > 0), n_t, nbar)
        v = (D.astype(np.float64) ** 2 / 4.0 * (n_t / nbar)[:, None]).mean(axis=0)
        sig = np.sqrt(v[None, :] * (nbar / n_t)[:, None])
        z = np.divide(M, sig, out=np.zeros_like(M, dtype=np.float64), where=sig > 0)
        rows = np.array([list(targets).index(t) for t in mine])
        same = np.sign(z) == np.sign(Cm[np.ix_(rows, hcols)])
        conf = np.abs(z) > 2
        agree[np.ix_(rows, hcols)] += same & conf
        oppose[np.ix_(rows, hcols)] += (~same) & conf
        sc = np.sign(Cm[np.ix_(rows, hcols)])
        zsum[np.ix_(rows, hcols)] += np.clip(z, -6, 6) * sc
        ncov[np.ix_(rows, hcols)] += (sig > 0) & (sc != 0)
        if s in ('replogle_k562_gwps', 'viperturb_k562_filtered'):
            full = np.zeros(Cm.shape)
            full[np.ix_(rows, hcols)] = z * sc
            zk[s] = full
    net = agree - oppose
    stouffer = zsum / np.sqrt(np.maximum(ncov, 1.0))
    gv = ((zk['replogle_k562_gwps'] > 1) & (zk['viperturb_k562_filtered'] > 1)).astype(np.int8) - \
         ((zk['replogle_k562_gwps'] < -1) & (zk['viperturb_k562_filtered'] < -1)).astype(np.int8)
    np.savez_compressed(DATA_ROOT / 'campaign/20261019/h1_consensus.npz', net=net.astype(np.int8),
                        stouffer=stouffer.astype(np.float32), gv=gv, targets=targets, genes=hgenes)
    cons = np.clip(np.digitize(net, [-0.5, 0.5, 1.5]), 0, 3)               # <=-1 | 0 | 1 | >=2
    gi = {g: i for i, g in enumerate(hgenes)}
    ti = {t: i for i, t in enumerate(targets)}
    real = pl.read_parquet(REAL, columns=['target', 'feature', 'log2_fold_change', 'p_adj', 'ref_mean']).filter(
        pl.col('target').is_in(list(ti)) & pl.col('feature').is_in(list(gi)) & (pl.col('feature') != pl.col('target')))
    rr = real['target'].map_elements(ti.get, return_dtype=pl.Int64).to_numpy()
    gg = real['feature'].map_elements(gi.get, return_dtype=pl.Int64).to_numpy()
    L = np.full(Cm.shape, np.nan)
    L[rr, gg] = real['log2_fold_change'].to_numpy()
    S = np.zeros(Cm.shape, bool)
    S[rr, gg] = real['p_adj'].to_numpy() < 0.05
    ex = np.full(len(hgenes), np.nan)
    ex[gg] = np.log10(real['ref_mean'].to_numpy() + 1e-9)
    ex = np.nan_to_num(ex, nan=np.nanmin(ex))
    eb = np.clip(np.digitize(ex, np.quantile(ex, np.linspace(0, 1, NB + 1))[1:-1]), 0, NB - 1)
    nz = Cm != 0
    cb = np.clip(np.digitize(np.abs(Cm), np.quantile(np.abs(Cm[nz]), np.linspace(0, 1, NB + 1))[1:-1]), 0, NB - 1)
    de_all = S & nz & np.isfinite(L)
    print(f'consensus bins on DE entries (<=-1 / 0 / 1 / >=2): {[int((de_all & (cons == k)).sum()) for k in range(4)]}; '
          f'sign accuracy by bin: {[round(float(np.mean(np.sign(Cm[de_all & (cons == k)]) == np.sign(L[de_all & (cons == k)]))), 3) for k in range(4)]}')
    jz = np.clip(np.digitize(stouffer, [-1.0, 0.0, 1.0, 2.0, 3.0]), 0, 5)
    print('joint-z bins (<-1 / -1..0 / 0..1 / 1..2 / 2..3 / >3): n', [int((de_all & (jz == k)).sum()) for k in range(6)],
          'sign acc', [round(float(np.mean(np.sign(Cm[de_all & (jz == k)]) == np.sign(L[de_all & (jz == k)]))), 3)
                       if (de_all & (jz == k)).any() else None for k in range(6)])
    print('GWPS/VIP both agree with our sign (|z|>1): n', int((de_all & (gv == 1)).sum()), 'acc',
          round(float(np.mean(np.sign(Cm[de_all & (gv == 1)]) == np.sign(L[de_all & (gv == 1)]))), 3),
          '| both oppose: n', int((de_all & (gv == -1)).sum()), 'acc',
          round(float(np.mean(np.sign(Cm[de_all & (gv == -1)]) == np.sign(L[de_all & (gv == -1)]))), 3))
    qs = np.linspace(0, 1, 101)
    gate = S.sum(axis=1) >= 10
    rng = np.random.default_rng(0)
    order = rng.permutation(np.flatnonzero(gate))
    folds = [order[: len(order) // 2], order[len(order) // 2:]]

    def nmae(P, rows):
        return np.array([np.mean(np.abs(P[i, S[i] & np.isfinite(L[i])] - L[i, S[i] & np.isfinite(L[i])]))
                         / np.mean(np.abs(L[i, S[i] & np.isfinite(L[i])])) for i in rows])

    res = {}
    for arm in ('production (|c| decile)', '|c| decile x consensus', '|c| decile x joint z', '|c| decile x consensus, |lfc|<=1',
                'production, |lfc|<=1'):
        per = np.zeros(len(targets))
        for k in (0, 1):
            cal = np.zeros(Cm.shape, bool)
            cal[folds[1 - k]] = True
            de = cal & de_all
            if arm.startswith('production'):
                cell = cb
                ncell = NB
            elif 'joint z' in arm:
                cell = cb * 6 + jz
                ncell = NB * 6
            else:
                cell = cb * 4 + cons
                ncell = NB * 4
            acc = np.array([np.mean(np.sign(Cm[de & (cell == b)]) == np.sign(L[de & (cell == b)]))
                            if (de & (cell == b)).sum() >= 20 else np.nan for b in range(ncell)])
            if not arm.startswith('production'):                     # sparse cells fall back to their |c| decile
                fb = np.array([np.mean(np.sign(Cm[de & (cb == b)]) == np.sign(L[de & (cb == b)])) for b in range(NB)])
                acc = np.where(np.isfinite(acc), acc, np.repeat(fb, ncell // NB))
            qtab = np.array([np.quantile(np.abs(L[de & (eb[None, :] == b)]), qs)
                             if (de & (eb[None, :] == b)).sum() > 20 else np.zeros_like(qs) for b in range(NB)])
            p = acc[cell]
            tau = np.clip((p - 0.5) / np.maximum(p, 1e-9), 0, 1)
            mag = qtab[np.broadcast_to(eb[None, :], Cm.shape), np.clip(np.round(tau * 100).astype(int), 0, 100)]
            P = np.where(nz, np.sign(Cm) * np.maximum(mag * 1.15, 0.01), 0.0)
            if '<=1' in arm:
                P = np.clip(P, -1.0, 1.0)
            per[folds[k]] = nmae(P, folds[k])
        res[arm] = per[gate]
    b = res['production (|c| decile)']
    for arm, v in res.items():
        d = v - b
        print(f'{arm:26s} nmae {v.mean():.4f}  vs production {d.mean():+.4f}  better on {int((d < 0).sum())}/{len(d)} targets')


if __name__ == '__main__':
    main()
