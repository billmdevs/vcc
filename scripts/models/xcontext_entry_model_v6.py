"""Per-entry learned fusion, v6 (pre-registered 10-20 23:55): v5 that SEES production's own pooled rows.

v5 is mixed into production's FINISHED rows at a fixed 0.3 (board +0.0100), but it never sees those rows: it cannot
learn where production is already right. v6 keeps v5's network, features, losses and training targets, and adds
  1. per entry, production's pooled row for that context as unit vectors before and after the weak-row transform,
     plus both row norms (log) -- the screens' u0 pipeline (BREADTH fusion -> amplitude -> control-PCA smoothing ->
     cis x8 -> lever k30 -> weak transform; no incumbent, no entry model);
  2. each training row's MSE and InfoNCE terms weighted by its split-half reliability clip(cos(A_i, B_i), 0, 1), so a
     panel target that is 96% noise does not pull as hard as a strong responder;
  3. (v6b only) DepMap co-dependency: per target, the across-source mean unit response of its 10 most co-dependent
     genes (Pearson of CRISPRGeneEffect profiles) that the source screened, and how many there were.
"""
from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from vcc26.pooled_fusion import agreement, fuse, load_source, reexpress, se_shrink  # noqa: E402
from blend_bulk_abc import TS, control_pca_smooth, weak_ctrl_deflate, weak_pds_transform  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_combo import FAMILY  # noqa: E402
from panel_screen_v3 import BREADTH  # noqa: E402
from xcontext_entry_model_v2 import MLP  # noqa: E402
from xcontext_entry_model_v5 import SE_C, atlas_destination, features, source_profile, zscore  # noqa: E402
from xcontext_gate import unit  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

DEPMAP = Path('/mnt/scidrive/vcc-data/raw/depmap/CRISPRGeneEffect.csv')


def production_rows(c, screen, targets):
    """(pre, post): production's no-incumbent pooled rows for `targets` with `screen` as the destination, on the
    whole challenge axis -- before and after the weak-row transform."""
    z = np.load(ATLAS / screen / 'controls.npz')
    counts = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
    fam, lab = c.screens[screen]['family'], c.screens[screen]['lab']
    names = [n for n in BREADTH
             if n != screen and (c.screens[n]['family'] if n in c.screens else FAMILY[n][0]) != fam
             and (c.screens[n]['lab'] if n in c.screens else FAMILY[n][1]) != lab]
    return _production_rows(counts, targets, names)


def production_rows_context(ctx, targets):
    """The same rows for a challenge context, from its released control cells, every BREADTH source."""
    import anndata as ad
    counts = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X, dtype=np.float64)
    return _production_rows(counts, targets, list(BREADTH))


def _production_rows(counts, targets, names):
    axis = challenge.axis()
    share = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
    share /= share.sum()
    base = np.log1p(TS * share)
    raw = [load_source(n, targets, axis, center=True) for n in names]
    srcs = [se_shrink(reexpress(s, share, 'sens'), 1.5) for s in raw]
    fused, _ = fuse(srcs, {n: BREADTH[n] for n in names}, len(targets), len(axis))
    fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
    nF = np.linalg.norm(fused, axis=1, keepdims=True)
    agr = np.clip(np.nan_to_num(agreement(srcs, len(targets)), nan=0.0), 0.02, None)[:, None]
    P = control_pca_smooth(fused / np.maximum(nF, 1e-12) * nF ** 0.5 * agr, counts, targets, axis, 100, 0.3, 0.2)
    P[neighbours(targets, axis, 10_000) & (P < 0)] *= 8.0
    pre, _ = weak_ctrl_deflate(P, counts, targets, axis, 30, 0.8, 0.0)
    post, _ = weak_pds_transform(pre.copy(), raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
    return pre, post


_CODEP = {}


def codep_neighbours(k=10):
    """{gene: (its k most co-dependent genes, weights r^2 with r = max(Pearson, 0))} over DepMap CRISPRGeneEffect
    (Pearson across cell lines; the r^2 kernel is `pooled.py`'s gamma 2)."""
    if 'nb' in _CODEP:
        return _CODEP['nb']
    df = pd.read_csv(DEPMAP, index_col=0)
    names = np.array([c.split(' (')[0] for c in df.columns])
    X = df.to_numpy(dtype=np.float64)
    X = np.where(np.isfinite(X), X, np.nanmean(X, axis=0, keepdims=True))
    X -= X.mean(axis=0, keepdims=True)
    X /= np.maximum(np.linalg.norm(X, axis=0, keepdims=True), 1e-12)
    X = X.astype(np.float32)
    nb = {}
    for i0 in range(0, X.shape[1], 2000):
        C = X[:, i0:i0 + 2000].T @ X
        for j in range(C.shape[0]):
            C[j, i0 + j] = -np.inf
        top = np.argpartition(-C, k, axis=1)[:, :k]
        for j in range(C.shape[0]):
            r = np.maximum(C[j, top[j]], 0.0).astype(np.float64)
            nb[names[i0 + j]] = (list(names[top[j]]), r ** 2)
    _CODEP['nb'] = nb
    return nb


def codep_feature(c, srcs, targets, genes, dst, block=()):
    """Per target, over its 10 most co-dependent genes that a source screened: the r^2-weighted mean of their unit
    responses, raw and production-style (SE-shrunk, c 1.5, and re-expressed at the destination, as v5's 'R'), each
    neighbour's OWN gene zeroed first (its knockdown spike must not leak into the target's profile); averaged over
    sources. Returns (raw, production-style, neighbours used)."""
    nb = codep_neighbours()
    axis = challenge.axis()
    gpos = {g: i for i, g in enumerate(axis[genes])}
    p_dst = dst['share'][genes]
    s_dst = TS * p_dst / (1.0 + TS * p_dst)
    raw_out = np.zeros((len(targets), len(genes)), dtype=np.float64)
    prod_out = np.zeros((len(targets), len(genes)), dtype=np.float64)
    used = np.zeros(len(targets), dtype=np.float32)
    nsrc = np.zeros(len(targets), dtype=np.float32)
    for s in srcs:
        if s in block:
            continue
        r = c.rows(s)
        want = sorted({n for t in targets for n in nb.get(t, ([], None))[0] if n in r})
        if len(want) < 5:
            continue
        A, B = c.halves(s, want, genes)
        sm = c.mask(s)[genes]
        M = (A + B) / 2
        M[:, ~sm] = 0.0
        M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        D = A - B
        D[:, ~sm] = 0.0
        own = np.array([gpos.get(n, -1) for n in want])
        hit = np.flatnonzero(own >= 0)
        M[hit, own[hit]] = 0.0
        D[hit, own[hit]] = 0.0
        share_s, cells = source_profile(s)
        n_t = np.array([cells.get(n, np.nan) for n in want])
        nbar = np.nanmean(n_t) if np.isfinite(n_t).any() else 1.0
        n_t = np.where(np.isfinite(n_t) & (n_t > 0), n_t, nbar)
        v = (D.astype(np.float64) ** 2 / 4.0 * (n_t / nbar)[:, None]).mean(axis=0)
        sig2 = v[None, :] * (nbar / n_t)[:, None]
        M64 = M.astype(np.float64)
        shr = M64 * M64 ** 2 / (M64 ** 2 + SE_C * sig2 + 1e-30)
        p_src = share_s[genes]
        s_src = TS * p_src / (1.0 + TS * p_src)
        ratio = np.minimum(np.divide(s_dst, s_src, out=np.zeros_like(s_dst), where=s_src > 0), 1.0)
        U, R = unit(M64), unit(shr * ratio[None, :])
        pos = {n: i for i, n in enumerate(want)}
        for i, t in enumerate(targets):
            names, w = nb.get(t, ([], None))
            pick = [(pos[n], wt) for n, wt in zip(names, w if w is not None else []) if n in pos and wt > 0]
            if not pick:
                continue
            ii = np.array([x[0] for x in pick])
            ww = np.array([x[1] for x in pick])
            ww = ww / ww.sum()
            raw_out[i] += ww @ U[ii]
            prod_out[i] += ww @ R[ii]
            used[i] += len(ii)
            nsrc[i] += 1
    raw_out = np.divide(raw_out, nsrc[:, None], out=np.zeros_like(raw_out), where=nsrc[:, None] > 0)
    prod_out = np.divide(prod_out, nsrc[:, None], out=np.zeros_like(prod_out), where=nsrc[:, None] > 0)
    return raw_out.astype(np.float32), prod_out.astype(np.float32), used


def features_v6(c, srcs, targets, genes, dst, prod, block=(), codep=False):
    """v5's features, plus production's pooled rows (`prod`, None = left out) and the co-dependency columns
    (`codep`), z-scored like v5 (appended columns are standardised; v5's own columns are unchanged)."""
    X, ti = features(c, srcs, targets, genes, dst, block=block)
    ng = len(genes)
    cols = []
    if prod is not None:
        pre, post = prod
        pre, post = pre[ti][:, genes], post[ti][:, genes]
        cols += [unit(pre).reshape(-1), unit(post).reshape(-1), np.repeat(np.log1p(np.linalg.norm(pre, axis=1)), ng),
                 np.repeat(np.log1p(np.linalg.norm(post, axis=1)), ng)]
    if codep:
        Fr, Fp, used = codep_feature(c, srcs, [targets[i] for i in ti], genes, dst, block=block)
        cols += [Fr.reshape(-1), Fp.reshape(-1), np.repeat(np.log1p(used), ng)]
    if cols:
        extra = np.stack([np.asarray(col, dtype=np.float32) for col in cols], axis=1)
        np.nan_to_num(extra, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
        X = np.concatenate([X, extra], axis=1)
    return zscore(X, len(srcs)), ti


_PROD = {}


def prod_cached(c, screen, targets):
    key = (screen, tuple(targets))
    if key not in _PROD:
        _PROD[key] = production_rows(c, screen, list(targets))
    return _PROD[key]


def build_training(c, dest, srcs, hosts, n_targets, n_genes, rng, dev, codep=False, use_prod=True, weighted=True):
    """v5's training blocks (same hosts, targets, genes, truth, masks) plus production rows and row reliabilities."""
    axis = challenge.axis()
    panel = list(challenge.panel())
    pset = set(panel)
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
        gsel = np.sort(rng.choice(len(tgenes), size=min(n_genes, len(tgenes)), replace=False))
        g = tgenes[gsel]
        tt = responsive(c, tr, tgenes, n_targets)
        r = c.rows(tr)
        cand = [t for t in panel if t in r and t not in set(tt)]
        if cand:
            Ap, Bp = c.halves(tr, cand, tgenes)
            tt = tt + [t for t, ok in zip(cand, np.einsum('ij,ij->i', Ap, Bp) > 0) if ok][:n_targets]
        dst = atlas_destination(tr)
        A, B = c.halves(tr, tt, g)
        Y = (A + B) / 2
        X, ti = features_v6(c, srcs, tt, g, dst, prod_cached(c, tr, tt) if use_prod else None, block=blocked,
                            codep=codep)
        rel = np.clip(np.einsum('ij,ij->i', unit(A[ti].astype(np.float64)), unit(B[ti].astype(np.float64))), 0, 1)
        if not weighted:
            rel = np.ones_like(rel)
        nt, ng = len(ti), len(g)
        names = axis[g]
        gp = {x: i for i, x in enumerate(names)}
        own = np.array([gp.get(tt[i], -1) for i in ti])
        nce = ~np.isin(names, list(pset | set(tt)))
        blocks.append((tr, torch.from_numpy(X.reshape(nt, ng, -1).astype(np.float16)).to(dev),
                       torch.from_numpy(Y[ti].astype(np.float32)).to(dev), torch.from_numpy(own).to(dev),
                       torch.from_numpy(nce).to(dev), torch.from_numpy(rel.astype(np.float32)).to(dev)))
        print(f'    host {tr:26s} {nt:4d} targets, mean reliability {rel.mean():.3f}', flush=True)
        del X
    return blocks


def info_nce_weighted(P, Y, tau, w):
    Pn = torch.nn.functional.normalize(P, dim=1)
    Yn = torch.nn.functional.normalize(Y, dim=1)
    logits = Pn @ Yn.T / tau
    lab = torch.arange(len(P), device=P.device)
    a = torch.nn.functional.cross_entropy(logits, lab, reduction='none')
    b = torch.nn.functional.cross_entropy(logits.T, lab, reduction='none')
    return (0.5 * (a + b) * w).sum() / torch.clamp(w.sum(), min=1e-6)


def train(blocks, lam, tau, steps, batch, lr, dev, seed):
    torch.manual_seed(seed)
    model = MLP(blocks[0][1].shape[-1]).to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=lr)
    sizes = np.array([len(b[1]) for b in blocks], dtype=float)
    p = sizes / sizes.sum()
    rng = np.random.default_rng(seed)
    for _ in range(steps):
        _, X, Y, own, nce, rel = blocks[rng.choice(len(blocks), p=p)]
        rows = torch.from_numpy(rng.choice(len(X), size=min(batch, len(X)), replace=False)).to(dev)
        Xb, Yb, ob, rb = X[rows].float(), Y[rows], own[rows], rel[rows]
        P = model(Xb.reshape(-1, Xb.shape[-1])).reshape(Yb.shape)
        w = rb[:, None].expand_as(Yb).clone()
        hit = torch.nonzero(ob >= 0).squeeze(1)
        w[hit, ob[hit]] = 0.0                    # the board's mse drops each row's own gene
        loss = (((P - Yb) ** 2) * w).sum() / torch.clamp(w.sum(), min=1e-6)
        if lam > 0:
            loss = loss + lam * info_nce_weighted(P[:, nce], Yb[:, nce], tau, rb)
        opt.zero_grad()
        loss.backward()
        opt.step()
    model.eval()
    return model


def predict(c, srcs, targets, genes, dst, prod, models, dev, codep=False, chunk=16):
    X, ti = features_v6(c, srcs, targets, genes, dst, prod, codep=codep)
    X = X.reshape(len(ti), len(genes), -1)
    out = np.zeros((len(models), len(targets), len(genes)), dtype=np.float32)
    with torch.no_grad():
        for r0 in range(0, len(ti), chunk):
            xb = torch.from_numpy(X[r0:r0 + chunk]).to(dev)
            for k, m in enumerate(models):
                out[k, ti[r0:r0 + chunk]] = m(xb.reshape(-1, xb.shape[-1])).reshape(xb.shape[:2]).cpu().numpy()
            del xb
    return out


def heldout_predictions(c, dest, targets, genes, hosts, dev, seeds=(0, 1, 2), steps=400, lam=2.0, tau=0.1,
                        n_targets=200, n_genes=4000, codep=False, use_prod=True, weighted=True):
    """(n_seeds, n_targets, n_genes) for a held-out corpus destination, v6 trained on every allowed host."""
    srcs = c.allowed_sources(dest)
    blocks = build_training(c, dest, srcs, hosts, n_targets, n_genes, np.random.default_rng(0), dev, codep=codep,
                            use_prod=use_prod, weighted=weighted)
    models = [train(blocks, lam, tau, steps, 64, 1e-3, dev, s) for s in seeds]
    del blocks
    torch.cuda.empty_cache()
    P = predict(c, srcs, targets, genes, atlas_destination(dest), prod_cached(c, dest, targets) if use_prod else None,
                models, dev, codep=codep)
    return P.astype(np.float64), len(srcs)


def abc_predictions(c, contexts, incumbent_dir, out_dir, dev, seeds=(0, 1, 2), steps=400, lam=2.0, tau=0.1,
                    codep=False, use_prod=True, weighted=True):
    """v6 for the challenge contexts: trained on every host (no context is in the corpus), every corpus screen as a
    source, as `entry_model_abc.py --v5`; writes <ctx>.npz with the seed ensemble of unit predictions ('pred')."""
    import json
    from xcontext_entry_model_v2 import expr_profile
    from xcontext_entry_model_v5 import destination
    axis = challenge.axis()
    srcs = list(c.screens)
    hosts = [s for s in c.screens if (ATLAS / s / 'controls.npz').exists() and expr_profile(s, np.arange(10)) is not None]
    blocks = build_training(c, None, srcs, hosts, 200, 4000, np.random.default_rng(0), dev, codep=codep,
                            use_prod=use_prod, weighted=weighted)
    models = [train(blocks, lam, tau, steps, 64, 1e-3, dev, s) for s in seeds]
    del blocks
    torch.cuda.empty_cache()
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    genes = np.arange(len(axis))
    meta = {'model': {'codep': codep, 'production_rows': use_prod, 'reliability_weighted': weighted}, 'steps': steps,
            'seeds': list(seeds), 'hosts': hosts, 'contexts': {}}
    for ctx in contexts:
        import anndata as ad
        with np.load(Path(incumbent_dir) / f'{ctx}.npz') as f:
            targets, gnames = f['targets'].astype(str), f['genes'].astype(str)
        assert (gnames == axis).all()
        counts = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X, dtype=np.float64)
        prod = production_rows_context(ctx, list(targets)) if use_prod else None
        pred = predict(c, srcs, list(targets), genes, destination(counts), prod, models, dev, codep=codep)
        P = unit(pred.astype(np.float64)).mean(axis=0)
        np.savez_compressed(Path(out_dir) / f'{ctx}.npz', targets=targets, genes=gnames, pred=P.astype(np.float32))
        meta['contexts'][ctx] = {'covered_targets': int((np.linalg.norm(P, axis=1) > 0).sum())}
        print(ctx, json.dumps(meta['contexts'][ctx]), flush=True)
    (Path(out_dir) / 'config.json').write_text(json.dumps(meta, indent=1))
