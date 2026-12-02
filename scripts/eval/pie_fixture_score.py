"""Does Arc's PIE rank DE calls better than our own fusion, on a screen PIE never trained on?

Our DE members (nmae, fid, reach, jac) are driven by `call_lfc`: `build_context` ranks genes by
`|call_lfc|`, keeps the top `--calls`, and carries their signed magnitude into the emitter. Today
`call_lfc` is our source fusion. PIE outputs a per-gene DE probability and a predicted log2 fold
change, so it is a drop-in candidate for that ranking. This measures whether it is a better one.

Truth without shared noise. Each screen is held as two independent half-samples. The reference DE
set is defined from half A alone (top `--ref-k` genes by |A|), and every direction is scored
against **half B**, so the set definition and the truth share no noise. Arms are compared on the
same targets, same genes, same reference sets.

Three board analogues:
  * `fid`   -- fraction of reference-significant genes whose sign the arm gets right (chance 0.5);
  * `reach` -- deepest prefix of the reference set, walked in the ARM's confidence order, that
               holds >= 90% sign purity, as a fraction of the set (this is what `reach` rewards:
               a short, high-precision head at the top of the ordering);
  * `jac`   -- Jaccard of the arm's top-`ref-k` genes by confidence against the reference set.

The knocked-down gene itself is excluded throughout: PIE is trained with on-target knockdown
removed, and in production we always know which gene was targeted, so it is free for either arm.
Genes are restricted to those expressed above `--min-cpm` in that screen's own control cells,
which is the same `tested` mask the emitter applies before ranking.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import numpy as np
import scipy.sparse as sp

from vcc26 import challenge
from vcc26.atlas import ATLAS


def expressed(screen, keep, min_cpm):
    z = np.load(ATLAS / screen / 'controls.npz')
    x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))[:, keep]
    cpm = np.asarray(x.sum(axis=0)).ravel() * 1e6 / max(float(x.sum()), 1.0)
    return cpm > min_cpm


def flat_fusion(c, dest, targets, genes, unit):
    """The gate's leave-one-out fusion: every allowed source, centred, unit-normalised, averaged."""
    out = np.zeros((len(targets), len(genes)))
    n = np.zeros(len(targets))
    for s in c.allowed_sources(dest):
        r = c.rows(s)
        mine = [t for t in targets if t in r]
        if len(mine) < 5:
            continue
        A, B = c.halves(s, mine, genes)
        M = (A + B) / 2
        sm = c.mask(s)[genes]
        M[:, ~sm] = 0.0
        M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        pos = {t: i for i, t in enumerate(mine)}
        for i, t in enumerate(targets):
            j = pos.get(t)
            if j is not None:
                out[i] += unit(M[j:j + 1])[0]
                n[i] += 1
    out[n > 0] /= n[n > 0, None]
    return out, n


def reach_of(order, truth_sign, pred_sign, purity=0.9):
    """Deepest prefix of `order` whose running sign purity stays >= `purity`, as a fraction."""
    ok = (pred_sign[order] == truth_sign[order]).astype(np.float64)
    run = np.cumsum(ok) / np.arange(1, len(order) + 1)
    good = np.flatnonzero(run >= purity)
    return (good[-1] + 1) / len(order) if good.size else 0.0


def main():
    p = argparse.ArgumentParser()
    p.add_argument('screens', nargs='+')
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--fixture-root', type=Path, default=Path('/mnt/scidrive/pie/fixture'))
    p.add_argument('--ref-k', type=int, default=1000)
    p.add_argument('--min-cpm', type=float, default=5.0)
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261016/pie_fixture.json')
    a = p.parse_args()

    import sys
    sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
    import pyarrow.parquet as pq
    from xcontext_gate import Corpus, unit

    c = Corpus(a.corpus)
    axis = challenge.axis()
    gi = {g: i for i, g in enumerate(axis)}
    report = {}

    for screen in a.screens:
        d = a.fixture_root / screen
        f = pq.ParquetFile(d / 'predictions.parquet')
        tbl = f.read().to_pydict()
        pmeta = json.loads(f.schema_arrow.metadata[b'pie'].decode())
        pgenes = np.array(pmeta['genes']['arc_vcc_25'])
        keep = np.array([gi[g] for g in pgenes])              # challenge-axis positions
        exp = expressed(screen, keep, a.min_cpm)

        pert = np.array(tbl['perturbation'])
        P = np.array(tbl['p_de'], dtype=np.float32)
        L = np.array(tbl['lfc_pred'], dtype=np.float32)

        targets = [t for t in pert if t in c.rows(screen)]
        order = {t: i for i, t in enumerate(pert)}
        A, B = c.halves(screen, targets, keep)
        fused, ncov = flat_fusion(c, screen, targets, keep, unit)

        arms = {'flat_fusion': [], 'pie_p_de': [], 'pie_lfc': [], 'pie_x_fusion': []}
        kept = 0
        for i, t in enumerate(targets):
            if ncov[i] == 0:
                continue
            g = exp.copy()
            if t in gi:                                        # drop the on-target gene
                j = np.flatnonzero(keep == gi[t])
                if j.size:
                    g[j[0]] = False
            gidx = np.flatnonzero(g)
            if gidx.size < 2 * a.ref_k:
                continue
            Ai, Bi = A[i, gidx], B[i, gidx]
            ref = gidx[np.argsort(-np.abs(Ai))[:a.ref_k]]      # reference set from half A only
            rpos = np.searchsorted(gidx, ref)
            tsign = np.sign(B[i, ref])                         # truth from half B: no shared noise
            if (tsign == 0).all():
                continue
            k = order[t]
            cand = {
                'flat_fusion': (np.abs(fused[i, gidx]), np.sign(fused[i, gidx])),
                'pie_p_de': (P[k, gidx], np.sign(L[k, gidx])),
                'pie_lfc': (np.abs(L[k, gidx]), np.sign(L[k, gidx])),
            }
            fc = cand['flat_fusion'][0]
            pc = cand['pie_p_de'][0]
            rank = lambda v: np.argsort(np.argsort(v)) / max(len(v) - 1, 1)
            cand['pie_x_fusion'] = (rank(fc) + rank(pc), np.sign(L[k, gidx]))

            for name, (conf, sgn) in cand.items():
                fid = float((sgn[rpos] == tsign)[tsign != 0].mean())
                ro = rpos[np.argsort(-conf[rpos])]
                rc = reach_of(np.arange(len(ro)), tsign[np.argsort(-conf[rpos])],
                              sgn[ro])
                top = gidx[np.argsort(-conf)[:a.ref_k]]
                jac = len(np.intersect1d(top, ref)) / len(np.union1d(top, ref))
                arms[name].append((fid, rc, jac))
            kept += 1

        report[screen] = {k: np.array(v).mean(axis=0).tolist() for k, v in arms.items()}
        report[screen]['n_targets'] = kept
        print(f'\n=== {screen}  ({kept} targets, {int(exp.sum())} expressed genes, '
              f'ref set {a.ref_k}) ===')
        print(f'{"arm":>14s} {"fid":>8s} {"reach":>8s} {"jac":>8s}')
        for k, v in arms.items():
            m = np.array(v).mean(axis=0)
            print(f'{k:>14s} {m[0]:8.4f} {m[1]:8.4f} {m[2]:8.4f}')

    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(report, indent=1))
    print('\nwrote', a.out)


if __name__ == '__main__':
    main()
