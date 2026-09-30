"""Search the profile configuration jointly against the METRIC SUM, not against accuracy.

Every knob in this campaign was chosen one at a time and on accuracy -- transfer cosine -- and
this round measured the consequence: cosine and pds are anti-correlated, so four separate
accuracy wins (pooling, a third corpus, a corpus swap, a corpus down-weight) each lost more on
pds than they returned. All three 2025 podium teams instead optimised against the metrics
themselves. `vcc26.evalx.local_suite` makes that possible offline: pds is a retrieval score over
the effect matrix, so a configuration costs a second rather than a 40-minute emit-and-score.

Held out one screen at a time, so nothing is selected on the context it is scored against.
"""
from pathlib import Path
import argparse, csv, itertools, sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mse_optimize import halves, ATLAS                       # noqa: E402
from vcc26.evalx.local_suite import suite                    # noqa: E402


def context(held, srcs, panel, genes):
    mask = np.ones(len(genes), dtype=bool)
    for nm in [held] + srcs:
        mask &= np.load(ATLAS / nm / 'measured.npy')
    gsub = genes[mask]
    gi = {g: j for j, g in enumerate(gsub)}
    ht, HA, HB = halves(held, mask)
    hidx = {t: i for i, t in enumerate(ht)}
    S = {}
    for s in srcs:
        st, SA, SB = halves(s, mask)
        S[s] = ({t: i for i, t in enumerate(st)}, (SA + SB) / 2.0, SA, SB)
    shared = sorted(t for t in ht if t in panel)
    hr = np.array([hidx[t] for t in shared])
    TA, TB = HA[hr].copy(), HB[hr].copy()
    own = np.array([gi.get(t, -1) for t in shared])
    rows = np.arange(len(own))[own >= 0]
    TA[rows, own[own >= 0]] = 0.0
    TB[rows, own[own >= 0]] = 0.0
    # per-gene source reliability, from the SOURCES only
    num = np.zeros(TA.shape[1]); den = np.zeros(TA.shape[1])
    for m, _, SA, SB in S.values():
        got = np.array([m.get(t, -1) for t in shared]); ok = got >= 0
        num += np.einsum('pg,pg->g', SA[got[ok]], SB[got[ok]])
        den += 0.5 * (np.einsum('pg,pg->g', SA[got[ok]], SA[got[ok]])
                      + np.einsum('pg,pg->g', SB[got[ok]], SB[got[ok]]))
    rel = np.clip(num / np.maximum(den, 1e-12), 0.0, None)
    return dict(shared=shared, TA=TA, TB=TB, S=S, own=own, rel=rel, srcs=srcs)


def predict(ctx, *, alpha=1.0, w2=1.0, shrink=0.0, cap=0.0):
    shared, S, own = ctx['shared'], ctx['S'], ctx['own']
    P = np.zeros_like(ctx['TA']); wsum = np.zeros(len(shared))
    weights = {ctx['srcs'][0]: 1.0}
    if len(ctx['srcs']) > 1:
        weights[ctx['srcs'][1]] = w2
    for s in ctx['srcs']:
        w = weights[s]
        if w == 0:
            continue
        m, M = S[s][0], S[s][1]
        got = np.array([m.get(t, -1) for t in shared]); ok = got >= 0
        P[ok] += w * M[got[ok]]; wsum += w * ok
    P = P / np.maximum(wsum, 1e-9)[:, None]
    if shrink > 0:
        P = P * (ctx['rel'] / (ctx['rel'] + shrink))[None, :]
    if cap > 0:
        P = np.clip(P, -cap, cap)
    P = P * alpha
    rows = np.arange(len(own))[own >= 0]
    P[rows, own[own >= 0]] = 0.0
    return P


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--top', type=int, default=14)
    a = p.parse_args()
    genes = np.array([r[0] for r in csv.reader(open(Path.home() / 'vcc-data/challenge2026/gene_names.csv'))])
    if str(genes[0]).lower() in ('gene', 'gene_name', 'gene_names'):
        genes = genes[1:]
    with np.load(Path.home() / 'vcc-data/submissions/20260912_deseq_confident/effects/A.npz',
                 allow_pickle=True) as f:
        panel = set(f['targets'].astype(str).tolist())

    folds = [('orion_hek293t', ['orion_hct116', 'replogle_k562_gwps']),
             ('replogle_k562_gwps', ['orion_hct116', 'orion_hek293t']),
             ('orion_hct116', ['orion_hek293t', 'replogle_k562_gwps'])]
    ctxs = [(h, context(h, s, panel, genes)) for h, s in folds]
    for h, c in ctxs:
        print(f'fold {h}: {len(c["shared"])} panel targets, {c["TA"].shape[1]} genes')

    # alpha is held at 1.0: local pds is a COSINE retrieval score and therefore exactly
    # scale-invariant (verified -- identical to 4 dp across alpha 0.7/1.0/1.5), while the
    # EMITTED pds is not (0.8693 at alpha 0.7 down to 0.8240 at 0.15 through the real
    # scorer, because emission noise does not scale with the signal). So this harness must
    # not be used to choose alpha; it chooses DIRECTION and the emitter chooses magnitude.
    grid = list(itertools.product([1.0],
                                  [0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0],    # second-source weight
                                  [0.0, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6],  # reliability shrink
                                  [0.0]))
    print(f'\n{len(grid)} configurations x {len(ctxs)} folds\n')
    rows = []
    for alpha, w2, shrink, cap in grid:
        per = []
        for _, c in ctxs:
            P = predict(c, alpha=alpha, w2=w2, shrink=shrink, cap=cap)
            # Weight each member by its MEASURED fixture->board transfer, not equally. Entry
            # eZLJHFHoCxf8aLgXYztu gave nmae 149%, pds 41% (jac 127%, fid 44%, reach 26%), so a
            # fixture gain on nmae is worth ~3.6x the same gain on pds once it reaches the board.
            # Optimising the unweighted sum prefers pds and would ship the wrong trade.
            _, sc = suite(P, c['TA'], c['TB'], weights=(0.41, 1.0, 1.49))
            per.append(sc)
        mean = {k: float(np.mean([s[k] for s in per])) for k in ('pds', 'mse', 'nmae', 'sum', 'between')}
        worst = min(s['sum'] for s in per)
        rows.append((mean['sum'], worst, alpha, w2, shrink, cap, mean))
    rows.sort(reverse=True)
    print(f'{"alpha":>6s} {"w2":>5s} {"shrink":>7s} {"cap":>5s} | {"MEAN SUM":>9s} {"worst":>8s} '
          f'{"pds":>8s} {"mse":>8s} {"nmae":>8s} {"btwn":>7s}')
    for s, worst, alpha, w2, shrink, cap, mean in rows[:a.top]:
        print(f'{alpha:6.2f} {w2:5.2f} {shrink:7.2f} {cap:5.1f} | {s:+9.4f} {worst:+8.4f} '
              f'{mean["pds"]:+8.4f} {mean["mse"]:+8.4f} {mean["nmae"]:+8.4f} {mean["between"]:+7.4f}')
    base = [r for r in rows if (r[2], r[3], r[4], r[5]) == (1.0, 1.0, 0.0, 0.0)][0]
    b = base[6]
    print(f'\nSHIPPED-equivalent: transfer-weighted SUM {base[0]:+.4f}  worst {base[1]:+.4f}  '
          f'pds {b["pds"]:+.4f}  nmae {b["nmae"]:+.4f}  btwn {b["between"]:+.4f}')
    best = max(rows, key=lambda r: r[1])          # select on the WORST fold, not the mean
    m = best[6]
    print(f'BEST BY WORST FOLD: alpha {best[2]} w2 {best[3]} shrink {best[4]} -> '
          f'SUM {best[0]:+.4f}  worst {best[1]:+.4f}  pds {m["pds"]:+.4f}  nmae {m["nmae"]:+.4f}  '
          f'btwn {m["between"]:+.4f}')
    print(f'\nforecast on the board, applying the measured transfer ratios to the deltas:')
    dp, dn = m["pds"] - b["pds"], m["nmae"] - b["nmae"]
    print(f'  pds  {dp:+.4f} x 0.41 = {dp*0.41:+.4f}')
    print(f'  nmae {dn:+.4f} x 1.49 = {dn*1.49:+.4f}')
    print(f'  overall {(dp*0.41 + dn*1.49)/6:+.5f}")'.replace('")', "'"))
