"""Explore a split-half MSE surrogate; this is NOT the official capped metric.

Audit note (2026-09-30): formulas below describe the fixed-direction split-half
surrogate, under independent-error assumptions. They do not bound all models or
invert leaderboard MSE into biological cosine. Between-target cosine is a
diagnostic rather than a universal rejection threshold.

Historical motivation:

The member is `E||dhat - d||^2 / E||d||^2` over noise-corrected quantities, with 1.0 = predicting
the control. Estimated across the atlas's independent split halves, the cross term
<dhat - d_a, dhat - d_b> is unbiased for ||dhat - d_true||^2 and <d_a, d_b> for ||d_true||^2, so
both sides are corrected the way the official ratio is.

Two facts drive everything here:

1. **A gene we zero contributes exactly 1.0.** Predicting the control on gene g contributes
   d_true,g^2 to the numerator and the same to the denominator. So a gene where our prediction is
   noise contributes MORE than 1 and is pure loss -- removing it is free. Gene selection is
   therefore not truncation, it is declining to bet where we have no edge.
2. **Between-target contrast is a hard constraint, not a free variable.** Neighbour pooling raised
   per-target cosine 19-26% and cost -0.0334 on the board because it drove between-target cosine
   from 0.026 to 0.589 while real responses sit at 0.0125, and `pds` reads exactly that. Every arm
   here reports it, and an arm that inflates it is rejected however good its mse looks.

Operations are therefore restricted to ones that cannot inject a shared component: per-gene
scaling (identical for every target) and per-target scaling. Nothing averages across targets.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse, csv

import numpy as np
import scipy.sparse as sp

ATLAS = DATA_ROOT / 'atlas'
TS = 5e4
MSE_ANCHOR = (0.98807, 0.03729)


def bulk(counts):
    total = counts.sum(axis=-1, keepdims=True)
    return np.log1p(TS * counts / np.maximum(total, 1e-9))


def scaled_mse(raw):
    return min(max((raw - MSE_ANCHOR[0]) / (MSE_ANCHOR[1] - MSE_ANCHOR[0]), 0.0), 1.0)


def halves(name, mask, min_cells=25):
    root = ATLAS / name
    sums = np.load(root / 'sums.npy', mmap_mode='r')
    rows = list(csv.DictReader((root / 'targets.csv').open()))
    ctrl = sp.load_npz(root / 'controls.npz')
    n = ctrl.shape[0]
    order = np.random.default_rng(0).permutation(n)
    ba = bulk(np.asarray(ctrl[order[: n // 2]].sum(axis=0)).ravel()[mask])
    bb = bulk(np.asarray(ctrl[order[n // 2:]].sum(axis=0)).ravel()[mask])
    keep = [i for i, r in enumerate(rows)
            if float(r.get('cells_a', 0)) >= min_cells and float(r.get('cells_b', 0)) >= min_cells]
    targets = [rows[i]['target'] for i in keep]
    da = bulk(np.asarray(sums[0][keep], dtype=np.float64)[:, mask]) - ba[None, :]
    db = bulk(np.asarray(sums[1][keep], dtype=np.float64)[:, mask]) - bb[None, :]
    return targets, da, db


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held-out', default='orion_hek293t')
    p.add_argument('--sources', default='orion_hct116,replogle_k562_gwps')
    a = p.parse_args()
    genes = np.array([r[0] for r in csv.reader(open(DATA_ROOT / 'challenge2026/gene_names.csv'))])
    if str(genes[0]).lower() in ('gene', 'gene_name', 'gene_names'):
        genes = genes[1:]
    with np.load(DATA_ROOT / 'submissions/20260912_deseq_confident/effects/A.npz',
                 allow_pickle=True) as f:
        panel = set(f['targets'].astype(str).tolist())

    names = [a.held_out] + a.sources.split(',')
    mask = np.ones(len(genes), dtype=bool)
    for nm in names:
        mask &= np.load(ATLAS / nm / 'measured.npy')
    gsub = genes[mask]
    print(f'held out {a.held_out}; sources {a.sources}; {int(mask.sum())} common genes')

    ht, HA, HB = halves(a.held_out, mask)
    hidx = {t: i for i, t in enumerate(ht)}
    src = {}
    for s in a.sources.split(','):
        st, SA, SB = halves(s, mask)
        src[s] = ({t: i for i, t in enumerate(st)}, SA, SB)

    shared = sorted(t for t in ht if t in panel and any(t in m for m, _, _ in src.values()))
    gi = {g: j for j, g in enumerate(gsub)}
    own = np.array([gi.get(t, -1) for t in shared])
    hr = np.array([hidx[t] for t in shared])
    TA, TB = HA[hr].copy(), HB[hr].copy()
    P = np.zeros_like(TA)
    for m, SA, SB in src.values():
        got = np.array([m.get(t, -1) for t in shared])
        ok = got >= 0
        P[ok] += (SA[got[ok]] + SB[got[ok]]) / 2.0
    cov = np.zeros(len(shared))
    for m, _, _ in src.values():
        cov += np.array([1.0 if t in m else 0.0 for t in shared])
    P /= np.maximum(cov, 1)[:, None]
    for arr in (TA, TB, P):
        arr[np.arange(len(own))[own >= 0], own[own >= 0]] = 0.0
    print(f'{len(shared)} challenge-panel targets, mean sources/target {cov.mean():.2f}\n')

    D = float(np.einsum('pg,pg->p', TA, TB).mean())

    TM = (TA + TB) / 2.0

    def report(tag, Q):
        """J, K and the FLOOR. Sweeping alpha coarsely hides the answer: for any fixed
        direction the best reachable raw value is `1 - c^2`, attained at `alpha* = J/K`, so
        report that rather than whichever alpha happened to be on the grid."""
        K = float((Q ** 2).sum(axis=1).mean()) / D
        J = float(np.einsum('pg,pg->p', Q, TM).mean()) / D
        c = J / np.sqrt(K) if K > 0 else 0.0
        floor = 1.0 - c * c
        astar = J / K if K > 0 else 0.0
        N = Q / np.maximum(np.linalg.norm(Q, axis=1, keepdims=True), 1e-12)
        C = N @ N.T
        bt = float(C[~np.eye(len(C), dtype=bool)].mean())
        nz = float((Q != 0).sum(axis=1).mean())
        gate = 'SCORES' if floor < MSE_ANCHOR[0] else '  --  '
        print(f'{tag:40s} c {c:7.4f}  floor {floor:7.4f} {gate}  scaled {scaled_mse(floor):+7.4f}  '
              f'a* {astar:6.3f}  btwn {bt:+6.4f}  genes {nz:6.0f}')
        return floor

    print(f'gate: floor must be < {MSE_ANCHOR[0]}\n')
    report('our transfer (all common genes)', P)

    # per-gene reproducibility of the SOURCE, computed without ever touching the held-out context
    print()
    rel_num = np.zeros(P.shape[1]); rel_den = np.zeros(P.shape[1])
    for m, SA, SB in src.values():
        got = np.array([m.get(t, -1) for t in shared]); ok = got >= 0
        rel_num += np.einsum('pg,pg->g', SA[got[ok]], SB[got[ok]])
        rel_den += 0.5 * (np.einsum('pg,pg->g', SA[got[ok]], SA[got[ok]])
                          + np.einsum('pg,pg->g', SB[got[ok]], SB[got[ok]]))
    gene_rel = rel_num / np.maximum(rel_den, 1e-12)
    print(f'per-gene source reliability: median {np.median(gene_rel):+.4f}  '
          f'frac>0 {float((gene_rel>0).mean()):.3f}  frac>0.05 {float((gene_rel>0.05).mean()):.3f}')
    np.save('/tmp/claude-1000/-home-billmdevs-devs-opus-dei-R-D-ai4science-vicells-vcc/cd75e12b-0983-42ff-9d61-7427e27e11b3/scratchpad/gene_rel.npy', gene_rel)

    print()
    for thr in [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40]:
        keepg = gene_rel > thr
        if keepg.sum() < 20:
            continue
        report(f'source reliability > {thr:.2f}', P * keepg[None, :])
    print()
    # continuous reliability weighting instead of a hard cut: w_g = rel/(rel + k), the
    # empirical-Bayes shrink toward zero. Identical for every target, so it cannot inject a
    # shared component the way neighbour pooling did.
    for k in [0.02, 0.05, 0.10, 0.20, 0.40]:
        w = np.clip(gene_rel, 0.0, None)
        report(f'reliability shrink w = rel/(rel+{k:.2f})', P * (w / (w + k))[None, :])
