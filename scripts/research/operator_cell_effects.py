"""G3: blend the per-cell (DE) fusion direction 50/50 with an operator-transferred version.

The pipeline transfers a source's response to the destination unchanged, up to a scale. The
leave-one-context-out measurement in `xcontext_transfer_operator.py` says that identity is wrong
in 40/40 non-sibling pairs: a ridge operator fitted in a 128-dim program basis raises the
disattenuated transfer cosine from 0.056 to 0.276. In the POOLED channel that gain cannot be
used -- it is purely directional and so costs pds in 15/15 contexts -- but fid, reach, jac and
nmae score no discrimination at all, so in the DE head it is free.

Measured on the H1 fixture against the official 400-cell reference, on top of the production
per-cell head at mix 0.75: reach 0.1105 -> 0.1222 raw (+0.013 scaled), sign accuracy 0.6031 ->
0.6003 (-0.010 scaled fid), net +0.004 scaled. Across the six destinations with official DE
tables the same change raised reach in 6/6 (0.1449 -> 0.1886 against a flat-fusion baseline).

Nothing from the destination's perturbations is used: the operators are fitted on OTHER screens
and the basis comes from the source screens, so this carries unchanged to D/E/F.

    python scripts/research/operator_cell_effects.py --out-dir <dir> --mu 0.75
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys

import numpy as np

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable

import vcc26.pooled_fusion as pf                                        # noqa: E402
from cell_blend_effects import WEIGHTS, blend                           # noqa: E402
from vcc26 import challenge                                             # noqa: E402
from vcc26.pooled_fusion import fuse, load_source, se_shrink            # noqa: E402
from xcontext_gate import Corpus, unit                                  # noqa: E402
from xcontext_rank_ceiling import randomized_rsv, responsive            # noqa: E402
from xcontext_transfer_operator import fit_ridge                        # noqa: E402

DATA = DATA_ROOT
# the production per-cell source set; the corpus only built the filtered VIPerturb screen
CORPUS_NAME = {'viperturb_k562': 'viperturb_k562_filtered'}


def build_operators(c, sources, genes, k, lam, n_fit, n_dict_rows, min_shared, log=print):
    """One destination-agnostic operator per source, fitted only on OTHER screens."""
    per = max(1, n_dict_rows // max(len(sources), 1))
    stack = []
    for s in sources:
        st = responsive(c, s, genes, per)
        if len(st) < 20:
            continue
        A, B = c.halves(s, st, genes)
        M = (A + B) / 2
        M[:, ~c.mask(s)[genes]] = 0.0
        stack.append(unit(M).astype(np.float32))
    U = randomized_rsv(np.concatenate(stack), k)
    del stack

    ops = {}
    for s in sources:
        Ts = []
        for other in c.screens:
            if other == s:
                continue
            if c.screens[other]['family'] == c.screens[s]['family']:
                continue
            if c.screens[other]['lab'] == c.screens[s]['lab']:
                continue
            shared = set(c.rows(s)) & set(c.rows(other))
            if len(shared) < min_shared:
                continue
            ordo = [t for t in responsive(c, other, genes, len(c.rows(other)))
                    if t in shared][:n_fit]
            if len(ordo) < min_shared:
                continue
            Aa, Bb = c.halves(s, ordo, genes)
            X = ((Aa + Bb) / 2) @ U.T
            Aa, Bb = c.halves(other, ordo, genes)
            Y = ((Aa + Bb) / 2) @ U.T
            Ts.append(fit_ridge(X, Y, lam * float(np.trace(X.T @ X)) / k))
        if Ts:
            ops[s] = np.mean(Ts, axis=0)
            log(f'  operator for {s:26s} averaged over {len(Ts)} destinations')
    return U, ops


def operator_fusion(c, U, ops, weights, targets, genes):
    """Weighted mean of the operator-transferred unit source directions, on the scored axis."""
    acc = np.zeros((len(targets), len(genes)))
    den = np.zeros(len(targets))
    for name, w in weights.items():
        if w <= 0:
            continue
        s = CORPUS_NAME.get(name, name)
        T = ops.get(s)
        if T is None or s not in c.screens:
            continue
        r = c.rows(s)
        mine = [t for t in targets if t in r]
        if len(mine) < 10:
            continue
        Aa, Bb = c.halves(s, mine, genes)
        raw = (Aa + Bb) / 2
        sm = c.mask(s)[genes]
        raw[:, ~sm] = 0.0
        raw[:, sm] -= raw[:, sm].mean(axis=0, keepdims=True)     # centred, as production
        tr = ((raw @ U.T) @ T.T) @ U
        pos = {t: i for i, t in enumerate(mine)}
        for i, t in enumerate(targets):
            j = pos.get(t)
            if j is not None:
                acc[i] += w * unit(tr[j])
                den[i] += w
    nz = den > 0
    acc[nz] /= den[nz, None]
    return acc, nz


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--incumbent-dir', type=Path,
                   default=DATA / 'submissions/20260929_cap_grade/effects')
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--corpus', type=Path, default=DATA / 'corpus_xctx')
    p.add_argument('--mu', type=float, default=0.75)
    p.add_argument('--operator-share', type=float, default=0.5,
                   help='weight of the operator-transferred direction inside the fusion')
    p.add_argument('--k', type=int, default=128)
    p.add_argument('--lam', type=float, default=0.1)
    p.add_argument('--n-fit', type=int, default=2000)
    p.add_argument('--n-dict-rows', type=int, default=8000)
    p.add_argument('--min-shared', type=int, default=250)
    p.add_argument('--eps-cpm', type=float, default=5.0)
    p.add_argument('--se-shrink', type=float, default=2.0)
    p.add_argument('--contexts', default='')
    a = p.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)

    c = Corpus(a.corpus)
    genes_axis = challenge.axis()
    # the destination is never a corpus screen here, so every screen is an allowed source
    corpus_sources = [CORPUS_NAME.get(n, n) for n, w in WEIGHTS.items() if w > 0]
    corpus_sources = [s for s in corpus_sources if s in c.screens]
    all_genes = np.arange(len(genes_axis))
    print(f'building the program basis and {len(corpus_sources)} operators', flush=True)
    U, ops = build_operators(c, corpus_sources, all_genes, a.k, a.lam, a.n_fit,
                             a.n_dict_rows, a.min_shared)

    pf.SPACE.update(kind='ratio', eps_cpm=a.eps_cpm)
    meta = {'mu': a.mu, 'operator_share': a.operator_share, 'k': a.k, 'lam': a.lam,
            'weights': WEIGHTS, 'se_shrink': a.se_shrink, 'eps_cpm': a.eps_cpm,
            'operators': sorted(ops), 'contexts': {}}
    cache = {}
    for ctx in (a.contexts or ''.join(challenge.contexts())):
        with np.load(a.incumbent_dir / f'{ctx}.npz') as f:
            targets = f['targets'].astype(str)
            genes = f['genes'].astype(str)
            lfc = f['lfc'].astype(np.float64)
        key = tuple(targets)
        if key not in cache:
            srcs = [load_source(n, targets, genes, center=True) for n in WEIGHTS if WEIGHTS[n] > 0]
            if a.se_shrink > 0:
                srcs = [se_shrink(s, a.se_shrink) for s in srcs]
            prod = fuse(srcs, WEIGHTS, len(targets), len(genes))[0]
            # the corpus is on the full challenge axis; the incumbent may be on a subset
            cols = np.array([np.flatnonzero(genes_axis == g)[0] if (genes_axis == g).any() else -1
                             for g in genes])
            if (cols < 0).any():
                raise ValueError('incumbent gene axis is not a subset of the challenge axis')
            oper_full, covered = operator_fusion(c, U, ops, WEIGHTS, list(targets), all_genes)
            cache[key] = (prod, oper_full[:, cols], covered)
        prod, oper, covered = cache[key]
        combined = unit(prod) + a.operator_share / (1 - a.operator_share) * unit(oper)
        combined = np.where(covered[:, None], combined, prod)
        out = blend(lfc, combined, a.mu)
        np.savez_compressed(a.out_dir / f'{ctx}.npz', targets=targets, genes=genes, lfc=out)
        cos_prod = np.median([float(unit(out[i]) @ unit(prod[i]))
                              for i in range(len(out)) if np.linalg.norm(prod[i]) > 0])
        frac = float(covered.mean())
        meta['contexts'][ctx] = {'median_cos_with_production_fusion': cos_prod,
                                 'targets_with_an_operator_prediction': frac}
        print(f'{ctx}: {frac:.3f} of targets covered by an operator, '
              f'median cos with the production fusion {cos_prod:.4f}', flush=True)
    (a.out_dir / 'config.json').write_text(json.dumps(meta, indent=1))
    print('wrote', a.out_dir)


if __name__ == '__main__':
    main()
