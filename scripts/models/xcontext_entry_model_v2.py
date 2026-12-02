"""Per-entry learned fusion, v2: on the GPU, with the full feature set and per-context scaling.

v1 (`xcontext_entry_model.py`, LightGBM on CPU) was the first design in this campaign to buy mse
without paying in pds -- blended 50/50 with the flat fusion it read mse +0.0131 scaled, pds
+0.0001, winning both members in 6 of 11 contexts. It lost both in exactly the three contexts
whose feature distributions sit furthest from the training set (gwps, jurkat, vcc2025_h1), which
is what this version attacks.

Three changes, each aimed at a v1 limitation:
  * **per-context standardisation** of every continuous feature, so a context with a different
    scale is not off the model's manifold -- the direct fix for the three losing folds;
  * **expression compatibility per source**: |log expr_dest(g) - log expr_src(g)|. A source that
    barely expresses a gene reports noise there, and v1 could not see that;
  * **all genes, not 1,200 sampled**, and an MLP on the 3090 instead of trees on the CPU, because
    leave-one-context-out costs 12 fits per configuration and that is what makes a search
    affordable.

Scored exactly as v1, with the gate's split-half estimator, so the numbers are comparable.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import numpy as np
import scipy.sparse as sp
import torch

from vcc26 import challenge
from vcc26.atlas import ATLAS
from xcontext_gate import ANCH_MSE, ANCH_PDS, Corpus, mse_raw, pds_of, unit
from xcontext_rank_ceiling import responsive


def expr_profile(screen, genes):
    """log1p CP-5e4 mean expression of a screen's control cells, on `genes`."""
    path = ATLAS / screen / 'controls.npz'
    if not path.exists():
        return None
    z = np.load(path)
    x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))[:, genes]
    if x.shape[0] < 500:
        return None
    tot = max(float(x.sum()), 1.0)
    return np.log1p(np.asarray(x.sum(axis=0)).ravel() * 5e4 / tot)


def features(c, dest, srcs, targets, genes, expr, src_expr, block=()):
    """(n_targets*n_genes, n_feat) float32, plus the kept-target index."""
    ns = len(srcs)
    S = np.zeros((ns, len(targets), len(genes)), dtype=np.float32)
    cov = np.zeros((ns, len(targets)), dtype=np.float32)
    nrm = np.zeros((ns, len(targets)), dtype=np.float32)
    for si, s in enumerate(srcs):
        if s in block:
            continue
        r = c.rows(s)
        mine = [t for t in targets if t in r]
        if len(mine) < 5:
            continue
        A, B = c.halves(s, mine, genes)
        M = (A + B) / 2
        sm = c.mask(s)[genes]
        M[:, ~sm] = 0.0
        M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        n = np.linalg.norm(M, axis=1)
        M = unit(M)
        pos = {t: i for i, t in enumerate(mine)}
        for i, t in enumerate(targets):
            j = pos.get(t)
            if j is not None:
                S[si, i] = M[j]
                cov[si, i] = 1.0
                nrm[si, i] = n[j]

    keep = cov.sum(axis=0) > 0
    ti = np.flatnonzero(keep)
    S, cov, nrm = S[:, ti], cov[:, ti], nrm[:, ti]
    nt, ng = len(ti), len(genes)
    den = np.maximum(cov.sum(axis=0), 1)[:, None]
    mean = S.sum(axis=0) / den
    sd = np.sqrt(np.maximum((S ** 2).sum(axis=0) / den - mean ** 2, 0))
    agree = np.sign(S).sum(axis=0) / den

    cols = [S[k].reshape(-1) for k in range(ns)]
    cols += [np.repeat(cov[k], ng) for k in range(ns)]
    cols += [np.repeat(np.log1p(nrm[k]), ng) for k in range(ns)]
    # expression compatibility: a source that barely expresses a gene can only report noise there
    for k, s in enumerate(srcs):
        se = src_expr.get(s)
        d = np.abs(expr - se) if se is not None else np.full(ng, np.nan)
        cols.append(np.tile(d, nt))
    cols += [mean.reshape(-1), sd.reshape(-1), agree.reshape(-1),
             np.repeat(cov.sum(axis=0), ng), np.tile(expr, nt)]
    X = np.stack(cols, axis=1).astype(np.float32)
    np.nan_to_num(X, copy=False, nan=0.0)
    return X, ti


def standardise(X, stats=None):
    """Per-context z-scoring: a context on a different scale is otherwise off the manifold."""
    if stats is None:
        mu = X.mean(axis=0)
        sd = X.std(axis=0)
        sd[sd < 1e-6] = 1.0
        stats = (mu, sd)
    return (X - stats[0]) / stats[1], stats


class MLP(torch.nn.Module):
    def __init__(self, d, h=256):
        super().__init__()
        self.net = torch.nn.Sequential(
            torch.nn.Linear(d, h), torch.nn.GELU(),
            torch.nn.Linear(h, h), torch.nn.GELU(),
            torch.nn.Linear(h, 1))

    def forward(self, x):
        return self.net(x).squeeze(-1)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--n-eval', type=int, default=300)
    p.add_argument('--n-train-targets', type=int, default=200)
    p.add_argument('--n-genes', type=int, default=4000)
    p.add_argument('--epochs', type=int, default=6)
    p.add_argument('--batch', type=int, default=65536)
    p.add_argument('--lr', type=float, default=1e-3)
    p.add_argument('--out', type=Path,
                   default=DATA_ROOT / 'campaign/20261011/entry_model_v2.json')
    a = p.parse_args()
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    c = Corpus(a.corpus)
    panel = set(challenge.panel())
    hosts = [s for s in c.screens if (ATLAS / s / 'controls.npz').exists()]
    rng = np.random.default_rng(0)
    rows = []
    print(f'device {dev}, {len(hosts)} host contexts', flush=True)

    for dest in hosts:
        genes = np.flatnonzero(c.mask(dest))
        srcs = c.allowed_sources(dest)
        if len(srcs) < 3:
            continue
        ex_d = expr_profile(dest, genes)
        if ex_d is None:
            continue
        src_expr = {s: expr_profile(s, genes) for s in srcs}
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
                continue
            tgenes = np.flatnonzero(c.mask(tr))
            ex_t = expr_profile(tr, tgenes)
            if ex_t is None:
                continue
            tsrc_expr = {s: expr_profile(s, tgenes) for s in srcs}
            tt = responsive(c, tr, tgenes, a.n_train_targets)
            gsel = rng.choice(len(tgenes), size=min(a.n_genes, len(tgenes)), replace=False)
            gsel.sort()
            A, _ = c.halves(tr, tt, tgenes[gsel])
            X, ti = features(c, tr, srcs, tt, tgenes[gsel], ex_t[gsel],
                             {k: (v[gsel] if v is not None else None) for k, v in tsrc_expr.items()},
                             block=blocked)
            X, _ = standardise(X)                       # per-context, fitted on that context
            XS.append(X)
            YS.append(A[ti].reshape(-1).astype(np.float32))
        if not XS:
            continue
        X = torch.from_numpy(np.concatenate(XS)).to(dev)
        y = torch.from_numpy(np.concatenate(YS)).to(dev)
        del XS, YS
        model = MLP(X.shape[1]).to(dev)
        opt = torch.optim.AdamW(model.parameters(), lr=a.lr)
        n = len(X)
        for ep in range(a.epochs):
            perm = torch.randperm(n, device=dev)
            tot = 0.0
            for i in range(0, n, a.batch):
                idx = perm[i:i + a.batch]
                opt.zero_grad()
                loss = torch.nn.functional.mse_loss(model(X[idx]), y[idx])
                loss.backward()
                opt.step()
                tot += float(loss) * len(idx)
            print(f'  {dest} epoch {ep + 1}/{a.epochs} loss {tot / n:.6f}', flush=True)
        del X, y
        torch.cuda.empty_cache()

        # score on the held-out context, all genes, in blocks
        A, B = c.halves(dest, tg, genes)
        e = np.einsum('ij,ij->i', A, B)
        pred = np.zeros((len(tg), len(genes)), dtype=np.float32)
        flat = np.zeros((len(tg), len(genes)))
        model.eval()
        BL = 3000
        stats = None
        with torch.no_grad():
            for g0 in range(0, len(genes), BL):
                gs = np.arange(g0, min(g0 + BL, len(genes)))
                Xb, ti = features(c, dest, srcs, tg, genes[gs], ex_d[gs],
                                  {k: (v[gs] if v is not None else None) for k, v in src_expr.items()})
                Xb, stats = standardise(Xb, stats)
                pb = model(torch.from_numpy(Xb).to(dev)).cpu().numpy()
                pred[np.ix_(ti, gs)] = pb.reshape(len(ti), len(gs))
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

        ok = (e > 0) & (covn > 0)
        names = challenge.axis()[genes]
        feat = np.array([i for i, g in enumerate(names) if g not in panel])
        row = {'dest': dest, 'n': int(ok.sum())}
        P64 = pred.astype(np.float64)
        for label, P in (('flat_fusion', flat), ('entry_model', P64),
                         ('half_half', unit(flat) + unit(P64))):
            row[f'{label}_mse'] = mse_raw(P[ok], A[ok], B[ok])
            row[f'{label}_pds'] = pds_of(P[ok][:, feat], A[ok][:, feat], B[ok][:, feat])
        rows.append(row)
        print(f'{dest:26s} | ' + ' | '.join(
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
