"""Can a per-gene shrinkage buy mse without paying nmae?

The two expression members read the SAME emitted profile over DIFFERENT gene sets: `mse` is a
squared error over all ~18.5k genes, while `nmae` is an L1 error over only the reference's
significant set (~120-300 genes per perturbation). A global scale therefore cannot separate
them -- shrinking to help mse drags nmae toward its 1.0 no-skill point -- but a shrinkage that
is strong on the bulk and weak on the genes we believe are responding might.

Everything is measured against a held-out screen's split-half signal, so the cosines and both
members are noise-corrected the way the official ratio is, and nothing reads the held-out
context's own responses when forming a prediction. The reference's significant set is proxied
by the top-|true delta| genes at the size the challenge actually shows (median n_real ~ 120),
which is the set nmae would be read over.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse, csv

import numpy as np
import scipy.sparse as sp

ATLAS = DATA_ROOT / 'atlas'
TS = 5e4
MSE_ANCHOR = (0.98807, 0.03729)
NMAE_ANCHOR = (1.00117, 0.39196)


def bulk(counts):
    total = counts.sum(axis=-1, keepdims=True)
    return np.log1p(TS * counts / np.maximum(total, 1e-9))


def scaled(value, anchor, clamp=False):
    s = (value - anchor[0]) / (anchor[1] - anchor[0])
    return min(max(s, 0.0), 1.0) if clamp else s


def measured_mask(name):
    return np.load(ATLAS / name / 'measured.npy')


def deltas(name, genes, mask, min_cells=25):
    root = ATLAS / name
    sums = np.load(root / 'sums.npy', mmap_mode='r')
    rows = list(csv.DictReader((root / 'targets.csv').open()))
    ctrl = sp.load_npz(root / 'controls.npz')
    n = ctrl.shape[0]
    order = np.random.default_rng(0).permutation(n)
    # Normalize INSIDE the common measured set. Each screen's pseudobulk otherwise puts the
    # whole TS budget across its own gene panel -- Replogle measures 7,679 of the 18,533 genes
    # and Orion nearly all of them -- so the same biology lands on different log1p scales and
    # averaging screens in that space is meaningless (measured: mixing five screens unrestricted
    # gave E||pred||^2 = 3067 against a true energy of 11, and a NEGATIVE cosine).
    ba = bulk(np.asarray(ctrl[order[: n // 2]].sum(axis=0)).ravel()[mask])
    bb = bulk(np.asarray(ctrl[order[n // 2:]].sum(axis=0)).ravel()[mask])
    keep = [i for i, r in enumerate(rows)
            if float(r.get('cells_a', 0)) >= min_cells and float(r.get('cells_b', 0)) >= min_cells]
    targets = [rows[i]['target'] for i in keep]
    da = bulk(np.asarray(sums[0][keep], dtype=np.float64)[:, mask]) - ba[None, :]
    db = bulk(np.asarray(sums[1][keep], dtype=np.float64)[:, mask]) - bb[None, :]
    index = {g: j for j, g in enumerate(np.asarray(genes)[mask])}
    own = np.array([index.get(t, -1) for t in targets])
    have = own >= 0
    r_ = np.arange(len(own))[have]
    da[r_, own[have]] = 0.0
    db[r_, own[have]] = 0.0
    return {t: (da[i], db[i]) for i, t in enumerate(targets)}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held-out', default='orion_hek293t')
    p.add_argument('--sources', default='orion_hct116,replogle_k562_gwps')
    p.add_argument('--n-sig', type=int, default=120)
    a = p.parse_args()
    genes = [r[0] for r in csv.reader(open(DATA_ROOT / 'challenge2026/gene_names.csv'))]
    if genes[0].lower() in ('gene', 'gene_name', 'gene_names'):
        genes = genes[1:]
    with np.load(DATA_ROOT / 'submissions/20260912_deseq_confident/effects/A.npz',
                 allow_pickle=True) as f:
        panel = set(f['targets'].astype(str).tolist())

    names = [a.held_out] + a.sources.split(',')
    mask = np.ones(len(genes), dtype=bool)
    for nm in names:
        mask &= measured_mask(nm)
    print(f'common measured genes across {len(names)} screens: {int(mask.sum())}')
    held = deltas(a.held_out, genes, mask)
    sources = {s: deltas(s, genes, mask) for s in a.sources.split(',')}
    # a target needs ONE source, not all of them: the essential-gene libraries (RPE1, HepG2)
    # carry no challenge targets, so intersecting every source empties the panel. Production
    # averages whichever sources measured the target, and so does this.
    shared = [t for t in held if t in panel and any(t in s for s in sources.values())]
    covered = {t: [s[t] for s in sources.values() if t in s] for t in shared}
    print(f'held out {a.held_out}; sources {list(sources)}; {len(shared)} challenge-panel targets; '
          f'mean sources/target {np.mean([len(v) for v in covered.values()]):.2f}\n')

    T = np.array([held[t][0] + held[t][1] for t in shared]) / 2.0     # truth, both halves
    TA = np.array([held[t][0] for t in shared])
    TB = np.array([held[t][1] for t in shared])
    P = np.array([np.mean([(x[0] + x[1]) / 2.0 for x in covered[t]], axis=0) for t in shared])

    D = float(np.einsum('pg,pg->p', TA, TB).mean())          # noise-corrected true energy
    cross = float(np.einsum('pg,pg->p', P, (TA + TB) / 2.0).mean())
    Ep = float((P ** 2).sum(axis=1).mean())
    c = cross / np.sqrt(Ep * D)
    print(f'  D = E||delta||^2 true      {D:9.4f}')
    print(f'  E||pred||^2               {Ep:9.4f}')
    print(f'  cosine(pred, true)        {c:9.4f}   -> best possible raw mse 1-c^2 = {1 - c*c:.4f}'
          f'  (scaled {scaled(1 - c*c, MSE_ANCHOR, True):+.4f})\n')

    # the set nmae is read over: the reference's strongest genes
    sig = np.argsort(-np.abs(T), axis=1)[:, :a.n_sig]
    rowid = np.arange(len(shared))[:, None]

    def members(W):
        """raw (mse, nmae) for prediction P scaled per-gene by W."""
        Q = P * W
        num = float(np.einsum('pg,pg->p', Q - TA, Q - TB).mean())     # noise-corrected
        mse = num / D
        pn, tn = Q[rowid, sig], T[rowid, sig]
        nmae = float(np.abs(pn - tn).sum() / np.abs(tn).sum())
        return mse, nmae

    print(f'{"arm":34s} {"raw mse":>9s} {"raw nmae":>9s} {"mse scl":>8s} {"nmae scl":>9s} {"sum":>8s}')
    def show(tag, W):
        m, nm = members(W)
        sm, sn = scaled(m, MSE_ANCHOR, True), scaled(nm, NMAE_ANCHOR)
        print(f'{tag:34s} {m:9.4f} {nm:9.4f} {sm:+8.4f} {sn:+9.4f} {sm+sn:+8.4f}')

    ones = np.ones_like(P)
    for al in [1.0, 0.7, 0.5, 0.35, 0.25, 0.15, 0.10]:
        show(f'global alpha {al:.2f}', ones * al)
    print()
    # graded: keep alpha_hi on OUR most-confident genes, alpha_lo on the bulk
    rank = np.argsort(-np.abs(P), axis=1)
    pos = np.empty_like(rank)
    np.put_along_axis(pos, rank, np.broadcast_to(np.arange(P.shape[1]), rank.shape), axis=1)
    for top in [120, 300, 1000, 3000]:
        for lo in [0.05, 0.10, 0.20]:
            for hi in [0.7, 1.0]:
                W = np.where(pos < top, hi, lo)
                show(f'top{top:<5d} hi {hi:.2f} lo {lo:.2f}', W)
