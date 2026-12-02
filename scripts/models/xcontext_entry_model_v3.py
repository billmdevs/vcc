"""Per-entry learned fusion, v3: trained on whole target panels with a contrastive (pds-aligned) term.

v1/v2 predict each (target, gene) entry from features of that entry -- what each source says there, how much the
sources agree, how comparable a gene's expression is between source and destination -- with no shared low-rank
bottleneck. v2 (GPU MLP) beat the flat fusion on mse in 11/12 held-out contexts but cost pds (4/12 better): pointwise
squared error pulls every target toward the conditional mean, which makes targets look alike, and pds scores exactly
the opposite -- discrimination. Net +0.0018 overall.

v3 keeps v2's feature builder unchanged and changes the objective and the yardstick:
  * batches are whole (targets x genes) panels from one training context, and the loss is
    MSE + lambda * InfoNCE over the batch's targets (cosine(pred_t, truth_t) must beat cosine(pred_t, truth_s), s != t);
  * held-out evaluation is ON-PANEL (the 2026 panel targets a destination covers with <A, B> > 0), against BREADTH's
    weighted fusion -- the production source set since 10-18 -- not only the equal-weight flat fusion.
Leave-one-context-out exactly as v2: the destination, its family and its lab never train; inside training, sources
that are siblings of the training context are blocked. lambda = 0 is the v2-style pointwise model on the same batches,
so the contrastive term's effect is isolated.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys
import time

import numpy as np
import torch

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from xcontext_entry_model_v2 import MLP, expr_profile, features, standardise  # noqa: E402
from xcontext_gate import Corpus, fuse, mse_raw, pds_of, unit  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

BREADTH_W = {'replogle_k562_gwps': 1, 'viperturb_k562_filtered': 1, 'orion_hct116': 2, 'orion_hek293t': 2,
             'kolf2026': 0.5, 'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1,
             'whitehead_h1': 1, 'vcc2025_h1_full': 2, 'telohaec_schnitzler': 1}
DESTS = ['orion_hct116', 'orion_hek293t', 'replogle_k562_gwps', 'telohaec_schnitzler', 'kolf2026']


def info_nce(P, Y, tau):
    Pn = torch.nn.functional.normalize(P, dim=1)
    Yn = torch.nn.functional.normalize(Y, dim=1)
    logits = Pn @ Yn.T / tau
    lab = torch.arange(len(P), device=P.device)
    return 0.5 * (torch.nn.functional.cross_entropy(logits, lab) + torch.nn.functional.cross_entropy(logits.T, lab))


def build_training(c, dest, srcs, hosts, n_targets, n_genes, rng, dev, v4=False):
    """Per training context: features (nt, ng, F), truth (nt, ng) and a loss mask over the sampled genes.

    `dest` and its family and lab never train; `dest=None` (a challenge context, no corpus truth) trains on every host.
    v3: the context's top `n_targets` responders, half-A truth, every sampled gene in the loss. v4 (10-18 review): truth
    is the mean of both halves; the context's own 2026-panel targets (<A, B> > 0, up to `n_targets`) train alongside its
    responders, so the model sees the weak regulators it is scored on; and the genes of the targets being trained are
    masked out of both loss terms, as the scorer removes perturbed genes."""
    axis = challenge.axis()
    panel = list(challenge.panel())
    blocks = []
    for tr in hosts:
        if dest is not None and (tr == dest or c.screens[tr]['family'] == c.screens[dest]['family']
                                 or c.screens[tr]['lab'] == c.screens[dest]['lab']):
            continue
        blocked = {s for s in srcs if s == tr or c.screens[s]['family'] == c.screens[tr]['family']
                   or c.screens[s]['lab'] == c.screens[tr]['lab']}
        if len(blocked) >= len(srcs) - 2:
            continue
        tgenes = np.flatnonzero(c.mask(tr))
        ex_t = expr_profile(tr, tgenes)
        if ex_t is None:
            continue
        gsel = np.sort(rng.choice(len(tgenes), size=min(n_genes, len(tgenes)), replace=False))
        tsrc = {s: expr_profile(s, tgenes) for s in srcs}
        tt = responsive(c, tr, tgenes, n_targets)
        if v4:
            r = c.rows(tr)
            cand = [t for t in panel if t in r and t not in set(tt)]
            if cand:
                Ap, Bp = c.halves(tr, cand, tgenes)
                ok = np.einsum('ij,ij->i', Ap, Bp) > 0
                tt = tt + [t for t, k in zip(cand, ok) if k][:n_targets]
        A, B = c.halves(tr, tt, tgenes[gsel])
        Y = (A + B) / 2 if v4 else A
        X, ti = features(c, tr, srcs, tt, tgenes[gsel], ex_t[gsel],
                         {k: (v[gsel] if v is not None else None) for k, v in tsrc.items()}, block=blocked)
        X, _ = standardise(X)
        nt, ng = len(ti), len(gsel)
        keep = ~np.isin(axis[tgenes[gsel]], tt) if v4 else np.ones(ng, bool)
        blocks.append((tr, torch.from_numpy(X.reshape(nt, ng, -1)).to(dev),
                       torch.from_numpy(Y[ti].astype(np.float32)).to(dev), torch.from_numpy(keep).to(dev)))
    return blocks


def predict_full(c, dest, srcs, targets, genes, ex, src_expr, models, dev, zero_genes=None, chunk=16):
    """(n_models, n_targets, n_genes) predictions with the features built over the WHOLE gene set at once.

    v3's held-out path built features per 3,000-gene block, so each source row was unit-normalised and its norm taken
    within the block, and the z-scoring was fitted on the first block only -- feature scales drifted block to block
    (found in the 10-18 review). Here every feature is computed and z-scored over all of `genes`, as in training.
    Rows no source covers stay 0; `zero_genes` (bool over `genes`, e.g. the panel targets) are set to 0."""
    X, ti = features(c, dest, srcs, list(targets), genes, ex, src_expr)
    X, _ = standardise(X)
    X = X.reshape(len(ti), len(genes), -1)
    out = np.zeros((len(models), len(targets), len(genes)), dtype=np.float32)
    with torch.no_grad():
        for r0 in range(0, len(ti), chunk):
            xb = torch.from_numpy(X[r0:r0 + chunk]).to(dev)
            for k, m in enumerate(models):
                out[k, ti[r0:r0 + chunk]] = m(xb.reshape(-1, xb.shape[-1])).reshape(xb.shape[:2]).cpu().numpy()
            del xb
    if zero_genes is not None:
        out[:, :, zero_genes] = 0.0
    return out


def train(blocks, d_in, lam, tau, steps, batch, lr, dev, seed):
    torch.manual_seed(seed)
    model = MLP(d_in).to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=lr)
    sizes = np.array([len(b[1]) for b in blocks], dtype=float)
    p = sizes / sizes.sum()
    rng = np.random.default_rng(seed)
    for step in range(steps):
        _, X, Y, keep = blocks[rng.choice(len(blocks), p=p)]
        rows = torch.from_numpy(rng.choice(len(X), size=min(batch, len(X)), replace=False)).to(dev)
        Xb, Yb = X[rows][:, keep], Y[rows][:, keep]
        P = model(Xb.reshape(-1, Xb.shape[-1])).reshape(Yb.shape)
        loss = torch.nn.functional.mse_loss(P, Yb)
        if lam > 0:
            loss = loss + lam * info_nce(P, Yb, tau)
        opt.zero_grad()
        loss.backward()
        opt.step()
    return model


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--dests', default=','.join(DESTS))
    p.add_argument('--lams', default='0,0.5,2')
    p.add_argument('--tau', type=float, default=0.1)
    p.add_argument('--n-train-targets', type=int, default=200)
    p.add_argument('--n-genes', type=int, default=4000)
    p.add_argument('--steps', type=int, default=300)
    p.add_argument('--batch', type=int, default=64)
    p.add_argument('--lr', type=float, default=1e-3)
    p.add_argument('--blends', default='0.25,0.5', help='model share w in (1-w) unit(BREADTH) + w unit(model)')
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261018/entry_model_v3.json')
    a = p.parse_args()
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    hosts = [s for s in c.screens if (ATLAS / s / 'controls.npz').exists() and expr_profile(s, np.arange(10)) is not None]
    lams = [float(x) for x in a.lams.split(',')]
    print(f'device {dev}; training hosts {hosts}', flush=True)
    rows = []
    for dest in a.dests.split(','):
        t0 = time.time()
        genes = np.flatnonzero(c.mask(dest))
        srcs = c.allowed_sources(dest)
        ex_d = expr_profile(dest, genes)
        src_expr = {s: expr_profile(s, genes) for s in srcs}
        cand = [t for t in c.rows(dest) if t in pset]
        A, B = c.halves(dest, cand, genes)
        e = np.einsum('ij,ij->i', A, B)
        tg = [t for t, ok in zip(cand, e > 0) if ok]
        A, B = A[e > 0], B[e > 0]
        feat = np.array([i for i, g in enumerate(axis[genes]) if g not in pset])
        rng = np.random.default_rng(0)
        blocks = build_training(c, dest, srcs, hosts, a.n_train_targets, a.n_genes, rng, dev)
        d_in = blocks[0][1].shape[-1]
        # held-out features for every panel target x gene, in gene blocks, standardised on the destination
        Xd, stats = [], None
        for g0 in range(0, len(genes), 3000):
            gs = np.arange(g0, min(g0 + 3000, len(genes)))
            Xb, ti = features(c, dest, srcs, tg, genes[gs], ex_d[gs],
                              {k: (v[gs] if v is not None else None) for k, v in src_expr.items()})
            Xb, stats = standardise(Xb, stats)
            Xd.append((gs, ti, Xb))
        covered = np.zeros(len(tg), bool)
        for _, ti, _ in Xd:
            covered[ti] = True
        Bw = {s: BREADTH_W.get(s, 0.0) for s in srcs}
        Fb, nzb, _ = fuse(c, dest, tg, genes, weights=Bw)
        Ff, nzf, _ = fuse(c, dest, tg, genes)
        ok = covered & nzb & nzf
        res = {'dest': dest, 'n_targets': int(ok.sum()), 'arms': {}}

        def score(P):
            return {'mse': mse_raw(P[ok], A[ok], B[ok]), 'pds': pds_of(P[ok][:, feat], A[ok][:, feat], B[ok][:, feat])}
        res['arms']['flat fusion'] = score(Ff)
        res['arms']['BREADTH fusion'] = score(Fb)
        for lam in lams:
            model = train(blocks, d_in, lam, a.tau, a.steps, a.batch, a.lr, dev, seed=0)
            model.eval()
            P = np.zeros((len(tg), len(genes)), dtype=np.float32)
            with torch.no_grad():
                for gs, ti, Xb in Xd:
                    P[np.ix_(ti, gs)] = model(torch.from_numpy(Xb).to(dev)).cpu().numpy().reshape(len(ti), len(gs))
            P = P.astype(np.float64)
            res['arms'][f'model lam{lam:g}'] = score(P)
            for w in [float(x) for x in a.blends.split(',')]:
                res['arms'][f'BREADTH+{w:g}model lam{lam:g}'] = score((1 - w) * unit(Fb) + w * unit(P))
            del model
            torch.cuda.empty_cache()
        rows.append(res)
        b = res['arms']['BREADTH fusion']
        print(f'\n{dest} (n={res["n_targets"]}, {len(blocks)} training contexts, {time.time() - t0:.0f}s)', flush=True)
        for name, m in res['arms'].items():
            print(f'   {name:24s} pds {m["pds"]:.4f} ({m["pds"] - b["pds"]:+.4f})   mse {m["mse"]:.4f} ({m["mse"] - b["mse"]:+.4f})',
                  flush=True)
        del blocks
        torch.cuda.empty_cache()
    print('\n=== vs BREADTH fusion ===')
    for name in [n for n in rows[0]['arms'] if n != 'BREADTH fusion']:
        dp = np.array([r['arms'][name]['pds'] - r['arms']['BREADTH fusion']['pds'] for r in rows])
        dm = np.array([r['arms'][name]['mse'] - r['arms']['BREADTH fusion']['mse'] for r in rows])
        print(f'   {name:24s} pds up {int((dp > 0).sum())}/{len(rows)} mean {dp.mean():+.4f} | mse not raised '
              f'{int((dm <= 0).sum())}/{len(rows)} mean {dm.mean():+.5f}')
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(rows, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
