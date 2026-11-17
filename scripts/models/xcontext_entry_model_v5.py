"""Per-entry learned fusion, v5: context- and noise-aware features, losses aligned with the scorer (10-18 review).

v3 (`xcontext_entry_model_v3.py`) passes inside production's pooled pipeline on pds (7/7) but, scored as the board
scores mse (each perturbation's own gene dropped, cell-eval2 #172), it adds nothing on mse: its apparent mse gain was
the on-target knockdown, which production's sources zero and the board ignores. Its inputs are also blind to what
production's fusion knows. v5 changes the inputs and the losses, not the network:

  per source (each target row, own gene zeroed as `load_source` does):
    * the raw unit response (v3's input), and production's version of it: SE-shrunk by the source's own split-half
      noise (`se_shrink`, c 1.5) and re-expressed at the destination (`reexpress` 'sens': x min(s(p_dst)/s(p_src), 1),
      s(p) = TS p / (1 + TS p)), unit-normalised;
    * the entry's split-half z (d / sigma) -- reproducible effect or sampling noise;
    * coverage, the row's norm, and the source's on-target knockdown in that row (reliability is monotone in it);
    * per-gene expression compatibility |e_dst - e_src| and the source-destination control-profile correlation;
  across sources: mean / sd / sign agreement of the production-style responses, mean raw response, the shares of
    covering sources with z > 2 and z < -2, and the covering count;
  destination: expression, each gene's loading on the destination's top-30 control-cell PCs, and the cross-source mean
    response projected onto those PCs at the gene.

Source expression comes from each screen's own non-targeting pseudobulk in the atlas (so the T-cell screens, which have
no control cells on disk, are no longer blank), destination expression from its control cells; both are shares over
the whole gene axis. Losses: truth is the mean of both halves; MSE drops each row's own gene (the board's mse); InfoNCE
drops every panel gene and the genes of the targets being trained (the board's pds). Training targets: each context's
top responders plus its own 2026-panel targets with <A, B> > 0. Features are always built over the whole requested gene
set at once (v3's held-out path built them per 3,000-gene block).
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
from vcc26.pooled_fusion import TS  # noqa: E402
from panel_screen_combo import control_axes  # noqa: E402
from xcontext_entry_model_v2 import MLP, standardise  # noqa: E402
from xcontext_entry_model_v3 import info_nce  # noqa: E402
from xcontext_gate import unit  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

_SRC = {}
SE_C = 1.5
N_PCS = 30
# v8 (10-31, Bill): the source-destination control correlation `rsd` mostly measures platform chemistry -- control
# profiles of Flex vs 10x screens correlate ~0.3-0.5, within a platform ~0.7-0.8 (`platform` clustering, JOURNAL 10-31
# 17:04) -- and zscore() leaves it raw. RSD_MODE 'platform' correlates log expression after centring each side on its
# platform's family-averaged control profile, then standardises by the mean / sd of that correlation over all corpus
# screen pairs. 'raw' (the default) is v5 / v7 byte for byte.
RSD_MODE = 'raw'
PLATFORM = {'tcell_rest': 'flex', 'tcell_stim8hr': 'flex', 'tcell_stim48hr': 'flex', 'vcc2025_h1_full': 'flex',
            'viperturb_k562': 'flex', 'viperturb_k562_filtered': 'flex',
            'replogle_k562_gwps': '10x', 'replogle_k562_essential': '10x', 'replogle_rpe1': '10x', 'nadig_hepg2': '10x',
            'nadig_jurkat': '10x', 'orion_hct116': '10x', 'orion_hek293t': '10x', 'kolf2026': '10x',
            'telohaec_schnitzler': '10x', 'whitehead_h1': '10x'}
_PLATFORM_FIT = {}


def source_profile(name):
    """(control share over the axis, {target: cells}) from the screen's own non-targeting pseudobulk in the atlas."""
    if name not in _SRC:
        root = ATLAS / name
        table = pd.read_csv(root / 'targets.csv')
        names = table.target.astype(str).to_numpy()
        k = int(np.flatnonzero(names == 'non-targeting')[0])
        sums = np.load(root / 'sums.npy', mmap_mode='r')
        ctrl = np.asarray(sums[0, k], dtype=np.float64) + np.asarray(sums[1, k], dtype=np.float64)
        _SRC[name] = (ctrl / max(ctrl.sum(), 1.0),
                      dict(zip(names, (table.cells_a + table.cells_b).to_numpy(dtype=np.float64))))
    return _SRC[name]


def destination(counts):
    """Destination profile from its control cells: axis share, log expression, and top control PCs on the full axis."""
    counts = sp.csr_matrix(counts)
    share = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
    share /= max(share.sum(), 1.0)
    axis = challenge.axis()
    keep, Vk = control_axes(counts, axis, list(challenge.panel()), N_PCS)
    V = np.zeros((Vk.shape[0], len(axis)), dtype=np.float32)
    V[:, keep] = Vk
    return {'share': share, 'expr': np.log1p(5e4 * share), 'V': V}


_DST = {}


def atlas_destination(name):
    if name not in _DST:
        z = np.load(ATLAS / name / 'controls.npz')
        _DST[name] = destination(sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape'])))
        _DST[name]['platform'] = PLATFORM.get(name)
    return _DST[name]


def platform_fit(c):
    """(mu, mean, sd) for RSD_MODE 'platform': per platform, the mean over families of each family's mean log control
    expression (genes a screen measures and expresses; NaN where no family has the gene), and the mean / sd of the
    centred correlation over all ordered pairs of corpus screens. Control profiles only (no perturbation data)."""
    if 'fit' in _PLATFORM_FIT:
        return _PLATFORM_FIT['fit']
    axis = challenge.axis()
    expr, ok = {}, {}
    for s in c.screens:
        share, _ = source_profile(s)
        expr[s] = np.log1p(5e4 * share)
        ok[s] = c.mask(s) & (share > 0)
    mu = {}
    for plat in ('flex', '10x'):
        fams = sorted({c.screens[s]['family'] for s in c.screens if PLATFORM[s] == plat})
        fam_means = []
        for f in fams:
            members = [s for s in c.screens if PLATFORM[s] == plat and c.screens[s]['family'] == f]
            num = np.sum([np.where(ok[s], expr[s], 0.0) for s in members], axis=0)
            den = np.sum([ok[s] for s in members], axis=0)
            fam_means.append(np.where(den > 0, num / np.maximum(den, 1), np.nan))
        F = np.array(fam_means)
        cnt = np.isfinite(F).sum(axis=0)
        mu[plat] = np.where(cnt > 0, np.nansum(F, axis=0) / np.maximum(cnt, 1), np.nan)
    vals = []
    for d in c.screens:
        for s in c.screens:
            if s == d:
                continue
            both = ok[s] & ok[d] & np.isfinite(mu[PLATFORM[s]]) & np.isfinite(mu[PLATFORM[d]])
            if both.sum() > 100:
                ed = expr[d][both] - mu[PLATFORM[d]][both]
                es = expr[s][both] - mu[PLATFORM[s]][both]
                vals.append(np.corrcoef(ed, es)[0, 1])
    _PLATFORM_FIT['fit'] = (mu, float(np.mean(vals)), float(np.std(vals)))
    assert len(axis) == len(mu['flex'])
    return _PLATFORM_FIT['fit']


def zscore(X, ns):
    """Per-context z-scoring of every column EXCEPT the source-destination correlations (columns 7ns..8ns): those are
    constant within a context by construction, so z-scoring would zero them and the model could never use them.
    They are already on a fixed [-1, 1] scale."""
    raw = np.zeros(X.shape[1], bool)
    raw[7 * ns:8 * ns] = True
    Xs, _ = standardise(X)
    Xs[:, raw] = X[:, raw]
    return Xs


def features(c, srcs, targets, genes, dst, block=()):
    """(n_kept_targets * n_genes, F) float32 and the kept-target index; `genes` index the challenge axis."""
    axis = challenge.axis()
    ns, nt, ng = len(srcs), len(targets), len(genes)
    gpos = {g: i for i, g in enumerate(axis[genes])}
    p_dst = dst['share'][genes]
    s_dst = TS * p_dst / (1.0 + TS * p_dst)
    e_dst = dst['expr'][genes]
    S = np.zeros((ns, nt, ng), dtype=np.float32)
    R = np.zeros((ns, nt, ng), dtype=np.float32)
    Z = np.zeros((ns, nt, ng), dtype=np.float32)
    cov = np.zeros((ns, nt), dtype=np.float32)
    nrm = np.zeros((ns, nt), dtype=np.float32)
    kd = np.zeros((ns, nt), dtype=np.float32)
    compat = np.zeros((ns, ng), dtype=np.float32)
    rsd = np.zeros(ns, dtype=np.float32)
    for si, s in enumerate(srcs):
        if s in block:
            continue
        rows = c.rows(s)
        mine = [t for t in targets if t in rows]
        if len(mine) < 5:
            continue
        A, B = c.halves(s, mine, genes)
        sm = c.mask(s)[genes]
        M = (A + B) / 2
        M[:, ~sm] = 0.0
        M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        D = (A - B)
        D[:, ~sm] = 0.0
        own = np.array([gpos.get(t, -1) for t in mine])
        hit = np.flatnonzero(own >= 0)
        knock = np.zeros(len(mine), dtype=np.float32)
        knock[hit] = M[hit, own[hit]]
        M[hit, own[hit]] = 0.0                     # production's sources zero the target's own gene
        D[hit, own[hit]] = 0.0
        share_s, cells = source_profile(s)
        n_t = np.array([cells.get(t, np.nan) for t in mine])
        nbar = np.nanmean(n_t) if np.isfinite(n_t).any() else 1.0
        n_t = np.where(np.isfinite(n_t) & (n_t > 0), n_t, nbar)
        v = (D.astype(np.float64) ** 2 / 4.0 * (n_t / nbar)[:, None]).mean(axis=0)
        sig2 = v[None, :] * (nbar / n_t)[:, None]
        M64 = M.astype(np.float64)
        shr = M64 * M64 ** 2 / (M64 ** 2 + SE_C * sig2 + 1e-30)
        p_src = share_s[genes]
        s_src = TS * p_src / (1.0 + TS * p_src)
        ratio = np.minimum(np.divide(s_dst, s_src, out=np.zeros_like(s_dst), where=s_src > 0), 1.0)
        z = np.divide(M64, np.sqrt(sig2), out=np.zeros_like(M64), where=sig2 > 0)
        n = np.linalg.norm(M64, axis=1)
        Mu, Ru = unit(M64), unit(shr * ratio[None, :])
        z = np.clip(z, -8, 8)
        pos = {t: i for i, t in enumerate(mine)}
        for i, t in enumerate(targets):
            j = pos.get(t)
            if j is not None:
                S[si, i], R[si, i], Z[si, i] = Mu[j], Ru[j], z[j]
                cov[si, i], nrm[si, i], kd[si, i] = 1.0, n[j], knock[j]
        e_src = np.log1p(5e4 * p_src)
        compat[si] = np.abs(e_dst - e_src)
        both = sm & (p_src > 0) & (p_dst > 0)
        if RSD_MODE == 'platform':
            mu, m_r, s_r = platform_fit(c)
            mu_d, mu_s = mu[dst.get('platform') or 'flex'][genes], mu[PLATFORM[s]][genes]
            okp = both & np.isfinite(mu_d) & np.isfinite(mu_s)
            if okp.sum() > 100:
                r = np.corrcoef(e_dst[okp] - mu_d[okp], e_src[okp] - mu_s[okp])[0, 1]
                rsd[si] = (r - m_r) / s_r
        elif both.sum() > 100:
            rsd[si] = np.corrcoef(e_dst[both], e_src[both])[0, 1]
    keep = cov.sum(axis=0) > 0
    ti = np.flatnonzero(keep)
    S, R, Z, cov, nrm, kd = S[:, ti], R[:, ti], Z[:, ti], cov[:, ti], nrm[:, ti], kd[:, ti]
    nk = len(ti)
    den = np.maximum(cov.sum(axis=0), 1.0)[:, None]
    meanR = R.sum(axis=0) / den
    sdR = np.sqrt(np.maximum((R ** 2).sum(axis=0) / den - meanR ** 2, 0.0))
    Vg = dst['V'][:, genes].astype(np.float32)
    load = np.linalg.norm(Vg, axis=0)
    proj = (meanR @ Vg.T) @ Vg
    cols = [S[k].reshape(-1) for k in range(ns)] + [R[k].reshape(-1) for k in range(ns)]
    cols += [Z[k].reshape(-1) for k in range(ns)]
    cols += [np.repeat(cov[k], ng) for k in range(ns)] + [np.repeat(np.log1p(nrm[k]), ng) for k in range(ns)]
    cols += [np.repeat(kd[k], ng) for k in range(ns)] + [np.tile(compat[k], nk) for k in range(ns)]
    cols += [np.full(nk * ng, rsd[k], dtype=np.float32) for k in range(ns)]
    cols += [(S.sum(axis=0) / den).reshape(-1), meanR.reshape(-1), sdR.reshape(-1),
             (np.sign(R).sum(axis=0) / den).reshape(-1), ((Z > 2).sum(axis=0) / den).reshape(-1),
             ((Z < -2).sum(axis=0) / den).reshape(-1), np.repeat(cov.sum(axis=0), ng),
             np.tile(e_dst, nk), np.tile(load, nk), proj.reshape(-1)]
    X = np.stack([np.asarray(col, dtype=np.float32) for col in cols], axis=1)
    np.nan_to_num(X, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
    return X, ti


def build_training(c, dest, srcs, hosts, n_targets, n_genes, rng, dev):
    """Per training context: fp16 features (nt, ng, F), both-half truth, own-gene column per row, InfoNCE gene mask.

    `dest`, its family and lab never train (`dest=None`: a challenge context, every host trains); sources that are
    siblings of the training context are blocked as features.
    """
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
        X, ti = features(c, srcs, tt, g, dst, block=blocked)
        X = zscore(X, len(srcs))
        nt, ng = len(ti), len(g)
        names = axis[g]
        gp = {x: i for i, x in enumerate(names)}
        own = np.array([gp.get(tt[i], -1) for i in ti])
        nce = ~np.isin(names, list(pset | set(tt)))
        blocks.append((tr, torch.from_numpy(X.reshape(nt, ng, -1).astype(np.float16)).to(dev),
                       torch.from_numpy(Y[ti].astype(np.float32)).to(dev), torch.from_numpy(own).to(dev),
                       torch.from_numpy(nce).to(dev)))
        del X
    return blocks


def train(blocks, lam, tau, steps, batch, lr, dev, seed):
    torch.manual_seed(seed)
    model = MLP(blocks[0][1].shape[-1]).to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=lr)
    sizes = np.array([len(b[1]) for b in blocks], dtype=float)
    p = sizes / sizes.sum()
    rng = np.random.default_rng(seed)
    for _ in range(steps):
        _, X, Y, own, nce = blocks[rng.choice(len(blocks), p=p)]
        rows = torch.from_numpy(rng.choice(len(X), size=min(batch, len(X)), replace=False)).to(dev)
        Xb, Yb, ob = X[rows].float(), Y[rows], own[rows]
        P = model(Xb.reshape(-1, Xb.shape[-1])).reshape(Yb.shape)
        w = torch.ones_like(Yb)
        hit = torch.nonzero(ob >= 0).squeeze(1)
        w[hit, ob[hit]] = 0.0                    # the board's mse drops each row's own gene
        loss = (((P - Yb) ** 2) * w).sum() / w.sum()
        if lam > 0:
            loss = loss + lam * info_nce(P[:, nce], Yb[:, nce], tau)
        opt.zero_grad()
        loss.backward()
        opt.step()
    model.eval()
    return model


def predict(c, srcs, targets, genes, dst, models, dev, chunk=16):
    """(n_models, n_targets, n_genes): features over the whole gene set at once, z-scored on it, rows in chunks."""
    X, ti = features(c, srcs, targets, genes, dst)
    X = zscore(X, len(srcs))
    X = X.reshape(len(ti), len(genes), -1)
    out = np.zeros((len(models), len(targets), len(genes)), dtype=np.float32)
    with torch.no_grad():
        for r0 in range(0, len(ti), chunk):
            xb = torch.from_numpy(X[r0:r0 + chunk]).to(dev)
            for k, m in enumerate(models):
                out[k, ti[r0:r0 + chunk]] = m(xb.reshape(-1, xb.shape[-1])).reshape(xb.shape[:2]).cpu().numpy()
            del xb
    return out


def heldout_predictions(c, dest, targets, genes, hosts, configs, dev, lam=2.0, tau=0.1, n_targets=200, n_genes=4000):
    """{(steps, seeds): (n_seeds, n_targets, n_genes)} for a held-out corpus destination; features built once."""
    srcs = c.allowed_sources(dest)
    blocks = build_training(c, dest, srcs, hosts, n_targets, n_genes, np.random.default_rng(0), dev)
    models = {cfg: [train(blocks, lam, tau, cfg[0], 64, 1e-3, dev, s) for s in cfg[1]] for cfg in configs}
    del blocks
    torch.cuda.empty_cache()
    dst = atlas_destination(dest)
    flat = [m for cfg in configs for m in models[cfg]]
    P = predict(c, srcs, targets, genes, dst, flat, dev)
    out, k = {}, 0
    for cfg in configs:
        out[cfg] = P[k:k + len(cfg[1])].astype(np.float64)
        k += len(cfg[1])
    return out, len(srcs)
