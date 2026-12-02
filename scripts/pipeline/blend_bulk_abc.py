"""Pooled-moment effects for A/B/C: incumbent direction blended with multi-source fusion.

Held out on four screens (H1, HCT116, HEK293T, VIPerturb K562), unit-direction blending at
lambda 0.2-0.35 raised the noise-corrected pooled cosine by 10-50% AND pds by 0.00-0.03
over the incumbent direction (scripts/eval/blend_heldout.py). This writes that blend for the
challenge contexts as `lfc`-keyed files that `build_from_effects.py --bulk-effects-dir`
reads, with each context's global amplitude chosen so its across-perturbation spread hits
`--ratio` times the claim estimated from that context's control cells
(scripts/eval/board_mse_budget.py).
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import os
import argparse
import json
import sys
sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from cell_eval2.metrics.delta import _across_pert_budget, _row_weights
from cell_eval2.moments import jackknife_correction
from vcc26 import challenge
from vcc26.pooled_fusion import ATLAS, TS, fuse, load_source

DATA = DATA_ROOT
WEIGHTS = {'replogle_k562_gwps': 1, 'viperturb_k562': 1, 'orion_hct116': 2, 'orion_hek293t': 2,
           'kolf2026': 0.5, 'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1}


def claim_estimate(counts, cols, n_targets, n_genes, groups=40, seed=7):
    rng = np.random.default_rng(seed)
    # Fewer than 400 controls (fixture bundles only, 10-31): draw with replacement; otherwise the call is unchanged.
    rows = np.concatenate([rng.choice(counts.shape[0], 400, replace=counts.shape[0] < 400) for _ in range(groups)])
    c = jackknife_correction(counts[rows], np.repeat(np.arange(groups), 400), groups, TS)
    w = _row_weights(n_targets, n_genes, cols)
    return float(w.mean() * c.mean() * n_targets)


def control_pca_smooth(direction, counts, targets, genes, k, retain, fraction, max_cells=10_000, seed=0):
    """Pull the strongest targets' pooled directions toward the context's own control-cell programs.

    PCs come from the context's control cells in the scored space (log1p(TS * x / depth)), centred, on the
    non-panel genes (the ones pds and mse score). For the top `fraction` of targets by norm, the part of
    the direction outside the top-k PCs is kept at `retain`, and the row norm is restored. Held out on
    four screens (S2 recipe, k 100, retain 0.3, fraction 0.1): C +15.5% on all four, pds -0.006
    (journal 10-06). Applied before the cis boost; uses only released control cells.
    """
    import torch
    keep = ~np.isin(genes, targets)
    rng = np.random.default_rng(seed)
    rows = np.sort(rng.choice(counts.shape[0], min(max_cells, counts.shape[0]), replace=False))
    x = sp.csr_matrix(counts[rows])[:, keep].astype(np.float64)
    depth = np.maximum(np.asarray(counts[rows].sum(axis=1)).ravel(), 1.0)
    x = sp.diags(TS / depth) @ x
    x.data = np.log1p(x.data)
    dev = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    xt = torch.from_numpy(x.toarray().astype(np.float32)).to(dev)
    xt -= xt.mean(dim=0, keepdim=True)
    torch.manual_seed(seed)
    _, _, v = torch.svd_lowrank(xt, q=k, niter=4)
    V = v.cpu().numpy().astype(np.float64)
    del xt, v
    out = direction.copy()
    D = out[:, keep]
    norms = np.linalg.norm(D, axis=1)
    n = max(1, int(np.ceil(fraction * len(D))))
    chosen = np.argpartition(norms, -n)[-n:]
    proj = (D[chosen] @ V) @ V.T
    sm = proj + retain * (D[chosen] - proj)
    sm *= (norms[chosen] / np.maximum(np.linalg.norm(sm, axis=1), 1e-12))[:, None]
    D[chosen] = sm
    out[:, keep] = D
    return out


def weak_ctrl_deflate(direction, counts, targets, genes, k, share_weak=0.8, retain=0.0, max_cells=10_000, seed=0):
    """Push the weakest targets' pooled directions OFF the context's dominant control-cell axes, keeping each row's norm.

    The complement of `control_pca_smooth`: there the strongest rows are pulled toward the control PCs (an mse lever);
    here the bottom `share_weak` of rows by non-panel norm keep only `retain` of their component in the span of the
    top-k control PCs (scored space log1p(TS * x / depth), centred, non-panel genes). Those axes carry programs that
    many perturbations share, so they make weak targets look alike to pds. After a public description by a competitor
    (William, transfer-protocol-v37a). On-panel screen, production pipeline held out on five control-bearing screens
    (journal 10-17, `panel_screen_combo.py`), applied before `weak_pds_transform`: pds up 5/5, mean +0.0092, mse mean
    -0.00006. It reads only released control cells, so it carries to any context.
    """
    import torch
    keep = ~np.isin(genes, targets)
    rng = np.random.default_rng(seed)
    rows = np.sort(rng.choice(counts.shape[0], min(max_cells, counts.shape[0]), replace=False))
    x = sp.csr_matrix(counts[rows])[:, keep].astype(np.float64)
    depth = np.maximum(np.asarray(counts[rows].sum(axis=1)).ravel(), 1.0)
    x = sp.diags(TS / depth) @ x
    x.data = np.log1p(x.data)
    dev = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    xt = torch.from_numpy(x.toarray().astype(np.float32)).to(dev)
    xt -= xt.mean(dim=0, keepdim=True)
    torch.manual_seed(seed)
    _, _, v = torch.svd_lowrank(xt, q=k, niter=4)
    V = v.cpu().numpy().astype(np.float64)          # (n_keep, k)
    del xt, v
    out = direction.copy()
    D = out[:, keep]
    norms = np.linalg.norm(D, axis=1)
    weak = norms <= np.quantile(norms, share_weak)
    X = D[weak]
    X = X - (1.0 - retain) * (X @ V) @ V.T
    X *= (norms[weak] / np.maximum(np.linalg.norm(X, axis=1), 1e-12))[:, None]
    D[weak] = X
    out[:, keep] = D
    return out, int(weak.sum())


def clean_source(source, V):
    """A copy of `source` with fixed study-level axes V (k x G, orthonormal rows) projected out of its effect and of
    both halves (SE shrinkage and the weak transform's z read the halves). KOLF (iPSC) raw agrees with non-stem
    sources at r 0.03-0.08 on panel targets; removing the top 3 PCs of its NON-panel responses lifts that to 0.17-0.28,
    and at its production weight 0.5 the cleaned source raised pds on 4/4 held-out on-panel destinations (mean +0.0076,
    mse mean -0.00058; journal 10-17, `panel_screen_kolf.py`). Up-weighting it to 2+ still loses."""
    from dataclasses import replace
    proj = lambda X: X - (X.astype(np.float64) @ V.T) @ V
    return replace(source, d=proj(source.d), da=proj(source.da), db=proj(source.db))


#: Remaining expression fraction of a gene by distance (kb, upper bin edge) from the target's TSS under Flex CRISPRi,
#: after the public H1 (Arc, Flex) calibration: 0.17 within 500 bp, 0.53 at 0.5-1 kb, weaker out to 50 kb.
H1FLEX_PROFILE = [(0.5, 0.17), (1, 0.53), (2, 0.75), (10, 0.85), (50, 0.92)]


def source_z(source):
    """Per-entry z of a loaded Source: d over its own split-half sampling noise (as in `se_shrink`)."""
    import pandas as pd
    table = pd.read_csv(ATLAS / source.name / 'targets.csv')
    cells = dict(zip(table.target.astype(str), (table.cells_a + table.cells_b).to_numpy(dtype=float)))
    n = np.array([cells.get(x, np.nan) for x in source.targets], dtype=float)
    nbar = np.nanmean(n)
    n = np.where(np.isfinite(n) & (n > 0), n, nbar)
    da, db = source.da.astype(np.float64), source.db.astype(np.float64)
    v = ((da - db) ** 2 / 4.0 * (n / nbar)[:, None]).mean(axis=0)
    z = source.d / (np.sqrt(v[None, :] * (nbar / n)[:, None]) + 1e-12)
    z[:, ~source.measured] = 0.0
    return z


def neighbour_prior(targets, genes, share, profile=H1FLEX_PROFILE, max_kb=50):
    """Pooled-space change at genes near each target's TSS from CRISPRi spreading alone, at the context's control share."""
    import pandas as pd
    ann = pd.read_csv(DATA / 'raw/annotation/ensembl110_genes.tsv', sep='\t').drop_duplicates('gene_name').set_index('gene_name')
    chrom = ann.chrom.astype(str).reindex(genes).to_numpy()
    tss = ann.tss.reindex(genes).to_numpy(dtype=np.float64)
    base = np.log1p(TS * share)
    out = np.zeros((len(targets), len(genes)))
    for r, t in enumerate(targets):
        if t not in ann.index:
            continue
        d = np.abs(tss - float(ann.at[t, 'tss']))
        near = np.flatnonzero((chrom == str(ann.at[t, 'chrom'])) & np.isfinite(d) & (d <= max_kb * 1000) & (genes != t))
        f = np.ones(len(near))
        lo = 0.0
        for edge, rem in profile:
            m = (d[near] > lo * 1000 - 1e-9) & (d[near] <= edge * 1000)
            f[m] = rem
            lo = edge
        out[r, near] = np.log1p(TS * share[near] * f) - base[near]
    return out


def weak_pds_transform(direction, sources, targets, genes, share, share_weak=0.8, cons_factor=0.5, topk=300, nbr_rel=1.0,
                       families=None, gate='votes', soft=False):
    """Sharpen the weakest targets' pooled directions for retrieval, keeping each row's norm (so the amplitude allocation,
    and with it most of C, is unchanged): on the non-panel genes of the bottom `share_weak` of rows by norm, (1) genes
    without cross-source sign consensus (>= 2 sources at |z| > 2 agreeing with the direction's sign, none opposing) are
    scaled by `cons_factor`; (2) only the `topk` largest entries are kept; (3) the Flex neighbour-knockdown prior, scaled
    to `nbr_rel` x the row norm, replaces entries it undercuts. Held out on four screens with the S4 recipe (journal
    10-07): pds +0.040, C -3.2%, i.e. about +0.010 overall by the calibrated objective. `sources` must be the centred
    sources BEFORE SE shrinkage (z is read from their split halves)."""
    keep = ~np.isin(genes, targets)
    up = np.zeros((len(targets), len(genes)))
    dn = np.zeros_like(up)
    if families is None:
        for s in sources:
            z = source_z(s)
            up[s.rows] += z > 2
            dn[s.rows] += z < -2
    else:
        # One vote per family (as `consensus_calls.py` does for the T-cell family): screens of one cell line or one
        # experiment are not independent evidence. A family votes up where any member is z > 2 and none z < -2, down
        # symmetrically; a within-family disagreement is no vote.
        groups = {}
        for s in sources:
            groups.setdefault(families.get(s.name, s.name), []).append(s)
        for members in groups.values():
            fu = np.zeros_like(up, dtype=bool)
            fd = np.zeros_like(dn, dtype=bool)
            for s in members:
                z = source_z(s)
                fu[s.rows] |= z > 2
                fd[s.rows] |= z < -2
            up += fu & ~fd
            dn += fd & ~fu
    out = direction.copy()
    D = out[:, keep]
    norms = np.linalg.norm(D, axis=1)
    weak = norms <= np.quantile(norms, share_weak)
    X = D[weak].copy()
    if gate == 'jointz':
        # continuous joint public evidence for the direction's sign (Stouffer, as the DE head's call order, 10-19):
        # full weight from joint z >= 2, `cons_factor` at <= 0, linear between
        zs = np.zeros((len(targets), len(genes)))
        nc = np.zeros_like(zs)
        for s in sources:
            z = source_z(s)
            zs[s.rows] += np.clip(z, -6, 6)
            nc[s.rows] += z != 0
        jz = np.sign(X) * (zs / np.sqrt(np.maximum(nc, 1.0)))[weak][:, keep]
        X *= cons_factor + (1 - cons_factor) * np.clip(jz / 2.0, 0.0, 1.0)
    else:
        u, d = up[weak][:, keep], dn[weak][:, keep]
        agree = np.where(X > 0, u, np.where(X < 0, d, 0))
        oppose = np.where(X > 0, d, np.where(X < 0, u, 0))
        X *= np.where((agree >= 2) & (oppose == 0), 1.0, cons_factor)
    if topk and topk < X.shape[1]:
        cut = -np.partition(-np.abs(X), topk - 1, axis=1)[:, topk - 1:topk]
        if soft:   # soft-threshold at the (topk+1)-th magnitude: the same support, no cliff at the boundary
            cut2 = -np.partition(-np.abs(X), topk, axis=1)[:, topk:topk + 1]
            X = np.sign(X) * np.maximum(np.abs(X) - cut2, 0.0)
        else:
            X = np.where(np.abs(X) >= cut, X, 0.0)
    if nbr_rel > 0:
        P = neighbour_prior(targets, genes, share)[weak][:, keep]
        n = np.linalg.norm(X, axis=1, keepdims=True)
        pn = np.linalg.norm(P, axis=1, keepdims=True)
        Ps = np.divide(P * nbr_rel * n, pn, out=np.zeros_like(P), where=pn > 0)
        X = np.where((Ps < -1e-12) & (Ps < X), Ps, X)
    X *= (norms[weak] / np.maximum(np.linalg.norm(X, axis=1), 1e-12))[:, None]
    D[weak] = X
    out[:, keep] = D
    return out, int(weak.sum())


def weak_source_blend(direction, source, base, targets, genes, weight=0.5, share=0.8):
    """Blend one source's own pooled direction into the weakest targets' rows, keeping each row's norm.

    On the H1 simulator (Arc's own Flex screen, 300 targets, board-like depth, journal 10-08) Replogle's K562 genome-wide
    screen is the only source whose responses identify WEAK targets (pds 0.748 there against 0.53-0.62 for Orion, CD4 T,
    KOLF and VIPerturb; Arc's guide IDs follow the Replogle dual-guide nomenclature), and the fusion gives it a tenth of
    the weight. Mixing its unit direction in at `weight` on the bottom `share` of rows by norm, before the cis boost and the
    weak-target sharpening: pds +0.013, C unchanged. `source` is the processed (re-expressed, SE-shrunk) Source;
    rows it does not cover are left alone."""
    keep = ~np.isin(genes, targets)
    G = np.zeros_like(direction)
    G[source.rows] = source.d
    G = np.maximum(base[None, :] + G, 0.0) - base[None, :]
    out = direction.copy()
    X, Gk = out[:, keep], G[:, keep]
    norms = np.linalg.norm(X, axis=1)
    nG = np.linalg.norm(Gk, axis=1)
    use = (norms <= np.quantile(norms, share)) & (nG > 0) & (norms > 0)
    V = (1 - weight) * X[use] / norms[use, None] + weight * Gk[use] / nG[use, None]
    V *= (norms[use] / np.maximum(np.linalg.norm(V, axis=1), 1e-12))[:, None]
    X[use] = V
    out[:, keep] = X
    return out, int(use.sum())


def cov_ramp(ncov, k):
    """CX2 (10-22): per-target multiplier of the entry-model mix weights, clip((ncov - 1) / k, 0, 1) for a target covered
    by ncov corpus screens (1 everywhere when k <= 0). Held out on the 13-view pooled screen, v3 / v7 rows built from one
    or two screens hurt the pooled row; k = 3 passed (JOURNAL 10-22 15:48)."""
    ncov = np.asarray(ncov, dtype=np.float64)
    if k <= 0:
        return np.ones_like(ncov)
    return np.clip((ncov - 1.0) / k, 0.0, 1.0)


def corpus_coverage(targets, corpus_dir):
    """Number of corpus screens measuring each target (every screen counts: the final contexts are new lines)."""
    sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
    from xcontext_gate import Corpus
    c = Corpus(corpus_dir)
    return np.array([sum(t in c.rows(s) for s in c.screens) for t in targets], dtype=np.int64)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--incumbent-dir', type=Path, default=DATA / 'submissions/20260929_cap_grade/effects')
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--lam', type=float, default=0.35)
    p.add_argument('--ratio', type=float, default=0.72,
                   help='target across-perturbation spread / estimated claim')
    p.add_argument('--center', type=int, default=1)
    p.add_argument('--contexts', default='', help='context letters (default: the bundle manifest), e.g. DEF')
    p.add_argument('--source-boost', default='',
                   help='name:multiplier pairs applied to the fusion weights, e.g. orion_hek293t:2 for a matched line')
    p.add_argument('--source-weight', default='',
                   help='name:weight pairs that SET a source weight, adding atlas sources outside the default set, '
                        'e.g. whitehead_h1:1 (applied before --source-boost)')
    p.add_argument('--cis-boost', type=float, default=1.0,
                   help='multiply predicted decreases at genes within --cis-window of the target TSS')
    p.add_argument('--cis-window', type=float, default=10_000)
    p.add_argument('--amp-beta', type=float, default=1.0, help='amplitude = fused_norm^beta * agreement^gamma')
    p.add_argument('--amp-gamma', type=float, default=0.0)
    p.add_argument('--ess-kappa', type=float, default=0.0,
                   help='multiply amplitude by 1 + kappa * essentiality (DepMap -gene effect, clipped at 0)')
    p.add_argument('--depmap-ids', default='A:ACH-000995,B:ACH-001086,C:ACH-000518',
                   help='context:DepMap ModelID; contexts without CRISPR data fall back to the pan-line mean')
    p.add_argument('--match-incumbent-alpha', type=float, default=0.0,
                   help='if > 0, set each context spread equal to the incumbent pooled moment at this alpha')
    p.add_argument('--reexpress', choices=['none', 'sens'], default='none',
                   help="'sens': shrink each source's effects to the context's expression level before fusion")
    p.add_argument('--se-shrink', type=float, default=0.0,
                   help='if > 0, shrink every source entry by its own sampling noise, d^3 / (d^2 + c sigma^2), after re-expression')
    p.add_argument('--ctrl-pca-k', type=int, default=0,
                   help="if > 0, smooth the strongest targets' directions toward the top-k PCs of the context's own "
                        "control cells (scored space), keeping --ctrl-pca-retain of the orthogonal part")
    p.add_argument('--ctrl-pca-retain', type=float, default=0.3)
    p.add_argument('--ctrl-pca-fraction', type=float, default=0.1, help='share of targets (largest norm) smoothed')
    p.add_argument('--weak-share', type=float, default=0.0,
                   help='if > 0, sharpen the weakest share of targets for retrieval (`weak_pds_transform`), after the cis boost')
    p.add_argument('--weak-cons-factor', type=float, default=0.5)
    p.add_argument('--clean-source', default='',
                   help='name:axes.npz[,...] -- project the axes in each file (key V) out of that source ("" = off)')
    p.add_argument('--weak-ctrl-deflate-k', type=int, default=0,
                   help='if > 0, push the weakest rows off the top-k control-cell PCs before `weak_pds_transform`')
    p.add_argument('--weak-ctrl-deflate-share', type=float, default=0.8)
    p.add_argument('--weak-ctrl-deflate-retain', type=float, default=0.0)
    p.add_argument('--weak-topk', type=int, default=300)
    p.add_argument('--model-dir', type=Path, default=None,
                   help="`entry_model_abc.py` output (<ctx>.npz, `pred`): mixed into the unit direction at --model-w")
    p.add_argument('--model-w', type=float, default=0.0,
                   help='if > 0, u <- unit((1 - w) u + w unit(pred)) after the incumbent blend, before the amplitude')
    p.add_argument('--model-end-dir', type=Path, default=None,
                   help='predictions for the END mix when they differ from --model-dir (e.g. v3 into u, v5 at the end)')
    p.add_argument('--model-end-w', type=float, default=0.0,
                   help='if > 0, mix unit(pred) into each FINAL pooled row (after the weak transform) at this weight, '
                        'row norm kept (v5 end mix)')
    p.add_argument('--model-cov-ramp-k', type=int, default=0,
                   help='CX2 (10-22): scale both model mix weights per target by clip((ncov - 1) / k, 0, 1), ncov = corpus '
                        'screens covering the target; 0 = off (shipped)')
    p.add_argument('--corpus', type=Path, default=Path(os.environ.get('VCC_CORPUS_DIR', DATA / 'corpus_xctx')),
                   help='corpus for --model-cov-ramp-k')
    p.add_argument('--weak-nbr-rel', type=float, default=1.0)
    p.add_argument('--weak-source-blend', type=float, default=0.0,
                   help="if > 0, blend --weak-source's own direction into the weakest --weak-source-share of rows at this "
                        "weight (`weak_source_blend`), after control-PCA smoothing and before the cis boost")
    p.add_argument('--weak-source', default='replogle_k562_gwps')
    p.add_argument('--weak-source-share', type=float, default=0.8)
    p.add_argument('--direction-weights', default='',
                   help="name:weight pairs; if set, each covered target's pooled DIRECTION comes from this sub-fusion alone "
                        "(amplitudes still from the full fusion; uncovered targets keep the blended direction)")
    p.add_argument('--kd-scale', type=float, default=0.0,
                   help="if > 0, weight each source per TARGET by its own on-target knockdown (`knockdown_factor`): full "
                        "weight at <= -(0.5 + scale) log2, 0.05 at >= -0.5")
    p.add_argument('--expr-gamma', type=float, default=0.0,
                   help="if > 0, weight each source per gene by its own pooled-space slope^gamma in the fusion (`fuse`)")
    a = p.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    meta = {'lam': a.lam, 'ratio': a.ratio, 'weights': WEIGHTS, 'center': a.center, 'contexts': {}}
    clean_spec = {}
    for item in filter(None, a.clean_source.split(',')):
        name, _, path = item.partition(':')
        clean_spec[name] = {'path': path}
    clean_axes = {n: np.load(v['path'])['V'].astype(np.float64) for n, v in clean_spec.items()}
    if a.reexpress != 'none':
        meta['reexpress'] = a.reexpress
    weights = dict(WEIGHTS)
    for item in filter(None, a.source_weight.split(',')):
        name, _, w = item.partition(':')
        if not (ATLAS / name / 'targets.csv').exists():
            raise ValueError(f'unknown atlas source {name}')
        weights[name] = float(w)
    for item in filter(None, a.source_boost.split(',')):
        name, _, mult = item.partition(':')
        if name not in weights:
            raise ValueError(f'unknown source {name}')
        weights[name] *= float(mult)
    meta['weights'] = weights
    for ctx in (a.contexts or ''.join(challenge.contexts())):
        with np.load(a.incumbent_dir / f'{ctx}.npz') as f:
            targets, genes, lfc = f['targets'].astype(str), f['genes'].astype(str), f['lfc'].astype(np.float64)
        counts = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X, dtype=np.float64)
        share = np.asarray(counts.sum(axis=0)).ravel()
        share /= share.sum()
        base = np.log1p(TS * share)
        q = share[None, :] * np.exp2(lfc)
        q /= q.sum(axis=1, keepdims=True)
        inc = np.log1p(TS * q) - base[None, :]
        sources = [load_source(n, targets, genes, center=bool(a.center)) for n in weights if weights[n] > 0]
        if clean_axes:
            sources = [clean_source(s, clean_axes[s.name]) if s.name in clean_axes else s for s in sources]
            meta['clean_source'] = {k: v['path'] for k, v in clean_spec.items()}
        raw_sources = sources
        if a.reexpress != 'none':
            from vcc26.pooled_fusion import reexpress
            sources = [reexpress(s, share, a.reexpress) for s in sources]
        if a.se_shrink > 0:
            from vcc26.pooled_fusion import se_shrink
            sources = [se_shrink(s, a.se_shrink) for s in sources]
            meta['se_shrink'] = a.se_shrink
        fused, den = fuse(sources, weights, len(targets), len(genes), expr_gamma=a.expr_gamma, kd_scale=a.kd_scale)
        if a.expr_gamma > 0:
            meta['expr_gamma'] = a.expr_gamma
        if a.kd_scale > 0:
            meta['kd_scale'] = a.kd_scale
        fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
        nI = np.linalg.norm(inc, axis=1, keepdims=True)
        nF = np.linalg.norm(fused, axis=1, keepdims=True)
        if a.model_cov_ramp_k > 0:
            ncov = corpus_coverage(list(targets), a.corpus)
            ramp = cov_ramp(ncov, a.model_cov_ramp_k)
            meta.setdefault('model_cov_ramp', {'k': a.model_cov_ramp_k, 'corpus': str(a.corpus)})[ctx] = {
                'targets_below_full': {str(t): float(r) for t, r in zip(targets, ramp) if r < 1.0}}
        u = (1 - a.lam) * inc / np.maximum(nI, 1e-12) + a.lam * fused / np.maximum(nF, 1e-12)
        u = u / np.maximum(np.linalg.norm(u, axis=1, keepdims=True), 1e-12)
        if a.direction_weights:
            dw = {k: float(v) for k, v in (x.split(':') for x in a.direction_weights.split(','))}
            dsrc = [s for s in sources if dw.get(s.name, 0) > 0]
            Fd, _ = fuse(dsrc, dw, len(targets), len(genes), expr_gamma=a.expr_gamma, kd_scale=a.kd_scale)
            Fd = np.maximum(base[None, :] + Fd, 0.0) - base[None, :]
            nd = np.linalg.norm(Fd, axis=1, keepdims=True)
            covered = nd[:, 0] > 0
            u[covered] = Fd[covered] / nd[covered]
            meta['direction_weights'] = dw
            meta.setdefault('direction_covered', {})[ctx] = int(covered.sum())
        if a.model_w > 0:
            with np.load(a.model_dir / f'{ctx}.npz') as f:
                mt, mg, mp = f['targets'].astype(str), f['genes'].astype(str), f['pred'].astype(np.float64)
            if not ((mt == targets).all() and (mg == genes).all()):
                raise ValueError(f'{ctx}: --model-dir targets/genes do not match the effects')
            nm = np.linalg.norm(mp, axis=1, keepdims=True)
            has = nm[:, 0] > 0
            if a.model_cov_ramp_k > 0:
                wv = a.model_w * ramp
                has = has & (wv > 0)
                mix = (1 - wv[has, None]) * u[has] + wv[has, None] * mp[has] / nm[has]
            else:
                mix = (1 - a.model_w) * u[has] + a.model_w * mp[has] / nm[has]
            u[has] = mix / np.maximum(np.linalg.norm(mix, axis=1, keepdims=True), 1e-12)
            meta['model_blend'] = {'dir': str(a.model_dir), 'w': a.model_w}
            meta.setdefault('model_rows', {})[ctx] = int(has.sum())
        amp = np.where(nF > 0, nF, nI)          # fused norm; incumbent norm where no source covers
        if a.amp_beta != 1.0 or a.amp_gamma != 0.0:
            from vcc26.pooled_fusion import agreement
            A = np.nan_to_num(agreement(sources, len(targets)), nan=0.0)
            amp = amp ** a.amp_beta * np.clip(A, 0.02, None)[:, None] ** a.amp_gamma
        if a.ess_kappa > 0:
            import pandas as pd
            ge = pd.read_csv(DATA / 'raw/depmap/CRISPRGeneEffect.csv', index_col=0)
            ge.columns = [c.split(' (')[0] for c in ge.columns]
            ge = ge.loc[:, ~ge.columns.duplicated()]
            pan = (-ge.mean(axis=0)).clip(lower=0).reindex(targets).fillna(0).to_numpy()
            ids = dict(x.split(':') for x in a.depmap_ids.split(',') if x)
            mid = ids.get(ctx)
            if mid in ge.index:
                own = (-ge.loc[mid]).clip(lower=0).reindex(targets).fillna(0).to_numpy()
                ess = 0.5 * (own + pan)
            else:
                ess = pan
            amp = amp * (1 + a.ess_kappa * ess)[:, None]
            meta.setdefault('essentiality', {})[ctx] = 'own+pan' if mid in ge.index else 'pan'
        direction = u * amp
        if a.ctrl_pca_k > 0:
            direction = control_pca_smooth(direction, counts, targets, genes, a.ctrl_pca_k, a.ctrl_pca_retain,
                                           a.ctrl_pca_fraction)
            meta['ctrl_pca'] = {'k': a.ctrl_pca_k, 'retain': a.ctrl_pca_retain, 'fraction': a.ctrl_pca_fraction}
        if a.weak_source_blend > 0:
            src = next((s for s in sources if s.name == a.weak_source), None)
            if src is None:
                raise ValueError(f'--weak-source {a.weak_source} is not among the fused sources')
            direction, n_blend = weak_source_blend(direction, src, base, targets, genes, a.weak_source_blend,
                                                   a.weak_source_share)
            meta['weak_source_blend'] = {'source': a.weak_source, 'weight': a.weak_source_blend,
                                         'share': a.weak_source_share}
            meta.setdefault('weak_source_rows', {})[ctx] = n_blend
        if a.cis_boost != 1.0:
            from cis_boost_effects import neighbours
            cis = neighbours(targets, genes, a.cis_window) & (direction < 0)
            direction[cis] *= a.cis_boost
            meta.setdefault('cis_entries', {})[ctx] = int(cis.sum())
        if a.weak_ctrl_deflate_k > 0:
            direction, n_defl = weak_ctrl_deflate(direction, counts, targets, genes, a.weak_ctrl_deflate_k,
                                                  a.weak_ctrl_deflate_share, a.weak_ctrl_deflate_retain)
            meta['weak_ctrl_deflate'] = {'k': a.weak_ctrl_deflate_k, 'share': a.weak_ctrl_deflate_share,
                                         'retain': a.weak_ctrl_deflate_retain}
            meta.setdefault('weak_ctrl_deflate_rows', {})[ctx] = n_defl
        if a.weak_share > 0:
            direction, n_weak = weak_pds_transform(direction, raw_sources, targets, genes, share, a.weak_share,
                                                   a.weak_cons_factor, a.weak_topk, a.weak_nbr_rel)
            meta['weak_pds'] = {'share': a.weak_share, 'cons_factor': a.weak_cons_factor, 'topk': a.weak_topk,
                                'nbr_rel': a.weak_nbr_rel, 'profile': H1FLEX_PROFILE}
            meta.setdefault('weak_rows', {})[ctx] = n_weak
        if a.model_end_w > 0:
            with np.load((a.model_end_dir or a.model_dir) / f'{ctx}.npz') as f:
                mt, mg, mp = f['targets'].astype(str), f['genes'].astype(str), f['pred'].astype(np.float64)
            if not ((mt == targets).all() and (mg == genes).all()):
                raise ValueError(f'{ctx}: --model-dir targets/genes do not match the effects')
            nd = np.linalg.norm(direction, axis=1, keepdims=True)
            nm = np.linalg.norm(mp, axis=1, keepdims=True)
            has = (nd[:, 0] > 0) & (nm[:, 0] > 0)
            if a.model_cov_ramp_k > 0:
                we = a.model_end_w * ramp
                has = has & (we > 0)
                mix = (1 - we[has, None]) * direction[has] / nd[has] + we[has, None] * mp[has] / nm[has]
            else:
                mix = (1 - a.model_end_w) * direction[has] / nd[has] + a.model_end_w * mp[has] / nm[has]
            direction[has] = mix / np.maximum(np.linalg.norm(mix, axis=1, keepdims=True), 1e-12) * nd[has]
            meta['model_end'] = {'dir': str(a.model_end_dir or a.model_dir), 'w': a.model_end_w}
            meta.setdefault('model_end_rows', {})[ctx] = int(has.sum())
        gi = {g: i for i, g in enumerate(genes)}
        cols = {k: gi[t] for k, t in enumerate(targets) if t in gi}
        row_w = _row_weights(len(targets), len(genes), cols)
        claim = claim_estimate(counts, cols, len(targets), len(genes))

        def bulk_at(s):
            b = np.maximum(base[None, :] + s * direction, 0.0)
            qq = np.expm1(b)
            qq /= qq.sum(axis=1, keepdims=True)
            return qq

        def budget(s):
            return _across_pert_budget(np.log1p(TS * bulk_at(s)), cols, row_w)

        qi = share[None, :] * np.exp2(0.25 * lfc)
        target_budget = a.ratio * claim
        if a.match_incumbent_alpha > 0:
            qm = share[None, :] * np.exp2(a.match_incumbent_alpha * lfc)
            qm /= qm.sum(axis=1, keepdims=True)
            target_budget = _across_pert_budget(np.log1p(TS * qm), cols, row_w)
        lo, hi = 0.0, 1.0
        while budget(hi) < target_budget and hi < 64:
            hi *= 2
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if budget(mid) < target_budget else (lo, mid)
        s = 0.5 * (lo + hi)
        qq = bulk_at(s)
        with np.errstate(divide='ignore', invalid='ignore'):
            bulk_lfc = np.where(share[None, :] > 0, np.log2(qq / share[None, :]), 0.0)
        bulk_lfc = np.nan_to_num(bulk_lfc, nan=0.0, posinf=0.0, neginf=0.0)
        np.savez_compressed(a.out_dir / f'{ctx}.npz', targets=targets, genes=genes, lfc=bulk_lfc)
        # Reference point: where the incumbent's own pooled moment sits at alpha 0.25.
        qi /= qi.sum(axis=1, keepdims=True)
        b_inc025 = _across_pert_budget(np.log1p(TS * qi), cols, row_w)
        meta['contexts'][ctx] = {'claim_estimate': claim, 'scale': s, 'budget': budget(s),
                                 'budget_over_claim': budget(s) / claim,
                                 'incumbent_alpha025_budget_over_claim': b_inc025 / claim,
                                 'covered_targets': int((den.sum(axis=1) > 0).sum())}
        print(ctx, json.dumps({k: round(v, 4) if isinstance(v, float) else v for k, v in meta['contexts'][ctx].items()}), flush=True)
    (a.out_dir / f"config_{''.join(a.contexts or challenge.contexts())}.json").write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
