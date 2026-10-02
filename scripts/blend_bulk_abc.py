"""Pooled-moment effects for A/B/C: incumbent direction blended with multi-source fusion.

Held out on four screens (H1, HCT116, HEK293T, VIPerturb K562), unit-direction blending at
lambda 0.2-0.35 raised the noise-corrected pooled cosine by 10-50% AND pds by 0.00-0.03
over the incumbent direction (scripts/blend_heldout.py). This writes that blend for the
challenge contexts as `lfc`-keyed files that `build_from_effects.py --bulk-effects-dir`
reads, with each context's global amplitude chosen so its across-perturbation spread hits
`--ratio` times the claim estimated from that context's control cells
(scripts/board_mse_budget.py).
"""
from pathlib import Path
import argparse
import json
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from cell_eval2.metrics.delta import _across_pert_budget, _row_weights
from cell_eval2.moments import jackknife_correction
from vcc26.pooled_fusion import TS, fuse, load_source

DATA = Path.home() / 'vcc-data'
WEIGHTS = {'replogle_k562_gwps': 1, 'viperturb_k562': 1, 'orion_hct116': 2, 'orion_hek293t': 2,
           'kolf2026': 0.5, 'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1}


def claim_estimate(counts, cols, n_targets, n_genes, groups=40, seed=7):
    rng = np.random.default_rng(seed)
    rows = np.concatenate([rng.choice(counts.shape[0], 400, replace=False) for _ in range(groups)])
    c = jackknife_correction(counts[rows], np.repeat(np.arange(groups), 400), groups, TS)
    w = _row_weights(n_targets, n_genes, cols)
    return float(w.mean() * c.mean() * n_targets)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--incumbent-dir', type=Path, default=DATA / 'submissions/20260929_cap_grade/effects')
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--lam', type=float, default=0.35)
    p.add_argument('--ratio', type=float, default=0.72,
                   help='target across-perturbation spread / estimated claim')
    p.add_argument('--center', type=int, default=1)
    p.add_argument('--contexts', default='ABC', help='context letters, e.g. DEF for the final phase')
    p.add_argument('--source-boost', default='',
                   help='name:multiplier pairs applied to the fusion weights, e.g. orion_hek293t:2 for a matched line')
    p.add_argument('--cis-boost', type=float, default=1.0,
                   help='multiply predicted decreases at genes within --cis-window of the target TSS')
    p.add_argument('--cis-window', type=float, default=10_000)
    p.add_argument('--amp-beta', type=float, default=1.0, help='amplitude = fused_norm^beta * agreement^gamma')
    p.add_argument('--amp-gamma', type=float, default=0.0)
    p.add_argument('--match-incumbent-alpha', type=float, default=0.0,
                   help='if > 0, set each context spread equal to the incumbent pooled moment at this alpha')
    a = p.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    meta = {'lam': a.lam, 'ratio': a.ratio, 'weights': WEIGHTS, 'center': a.center, 'contexts': {}}
    weights = dict(WEIGHTS)
    for item in filter(None, a.source_boost.split(',')):
        name, _, mult = item.partition(':')
        if name not in weights:
            raise ValueError(f'unknown source {name}')
        weights[name] *= float(mult)
    meta['weights'] = weights
    for ctx in a.contexts:
        with np.load(a.incumbent_dir / f'{ctx}.npz') as f:
            targets, genes, lfc = f['targets'].astype(str), f['genes'].astype(str), f['lfc'].astype(np.float64)
        counts = sp.csr_matrix(ad.read_h5ad(DATA / f'challenge2026/context_{ctx}.h5ad').X, dtype=np.float64)
        share = np.asarray(counts.sum(axis=0)).ravel()
        share /= share.sum()
        base = np.log1p(TS * share)
        q = share[None, :] * np.exp2(lfc)
        q /= q.sum(axis=1, keepdims=True)
        inc = np.log1p(TS * q) - base[None, :]
        sources = [load_source(n, targets, genes, center=bool(a.center)) for n in weights if weights[n] > 0]
        fused, den = fuse(sources, weights, len(targets), len(genes))
        fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
        nI = np.linalg.norm(inc, axis=1, keepdims=True)
        nF = np.linalg.norm(fused, axis=1, keepdims=True)
        u = (1 - a.lam) * inc / np.maximum(nI, 1e-12) + a.lam * fused / np.maximum(nF, 1e-12)
        u = u / np.maximum(np.linalg.norm(u, axis=1, keepdims=True), 1e-12)
        amp = np.where(nF > 0, nF, nI)          # fused norm; incumbent norm where no source covers
        if a.amp_beta != 1.0 or a.amp_gamma != 0.0:
            from vcc26.pooled_fusion import agreement
            A = np.nan_to_num(agreement(sources, len(targets)), nan=0.0)
            amp = amp ** a.amp_beta * np.clip(A, 0.02, None)[:, None] ** a.amp_gamma
        direction = u * amp
        if a.cis_boost != 1.0:
            from cis_boost_effects import neighbours
            cis = neighbours(targets, genes, a.cis_window) & (direction < 0)
            direction[cis] *= a.cis_boost
            meta.setdefault('cis_entries', {})[ctx] = int(cis.sum())
        gi = {g: i for i, g in enumerate(genes)}
        cols = {k: gi[t] for k, t in enumerate(targets) if t in gi}
        weights = _row_weights(len(targets), len(genes), cols)
        claim = claim_estimate(counts, cols, len(targets), len(genes))

        def bulk_at(s):
            b = np.maximum(base[None, :] + s * direction, 0.0)
            qq = np.expm1(b)
            qq /= qq.sum(axis=1, keepdims=True)
            return qq

        def budget(s):
            return _across_pert_budget(np.log1p(TS * bulk_at(s)), cols, weights)

        qi = share[None, :] * np.exp2(0.25 * lfc)
        target_budget = a.ratio * claim
        if a.match_incumbent_alpha > 0:
            qm = share[None, :] * np.exp2(a.match_incumbent_alpha * lfc)
            qm /= qm.sum(axis=1, keepdims=True)
            target_budget = _across_pert_budget(np.log1p(TS * qm), cols, weights)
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
        b_inc025 = _across_pert_budget(np.log1p(TS * qi), cols, weights)
        meta['contexts'][ctx] = {'claim_estimate': claim, 'scale': s, 'budget': budget(s),
                                 'budget_over_claim': budget(s) / claim,
                                 'incumbent_alpha025_budget_over_claim': b_inc025 / claim,
                                 'covered_targets': int((den.sum(axis=1) > 0).sum())}
        print(ctx, json.dumps({k: round(v, 4) if isinstance(v, float) else v for k, v in meta['contexts'][ctx].items()}), flush=True)
    (a.out_dir / 'config.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
