"""Does co-dependency pooling still win in the PRODUCTION representation?

The +34% to +91% gain was measured on atlas pseudobulk deltas in log1p(TS=5e4) space. What we
actually ship is DESeq2 log2 fold changes read from the signature corpora, which is a different
quantity with different noise, so the result has to be re-established there before it changes a
submission. Held-out context is a full genome-wide screen (xatlas_hek293t) scored on the 300
challenge targets against the sources we really use.

The truth here is the held-out screen's own DESeq2 estimate, which carries its own noise, so
every cosine below is attenuated by roughly sqrt(reliability). That attenuation multiplies both
arms equally, so the COMPARISON is sound while the absolute values are floors, not estimates.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse, json

import numpy as np

from vcc26.pooled import _corpus, pooled_effects, blend


def panel_rows(M, targets, panel):
    index = {t: i for i, t in enumerate(targets)}
    rows = np.array([index.get(t, -1) for t in panel])
    out = np.zeros((len(panel), M.shape[1]), dtype=np.float64)
    have = rows >= 0
    if have.any():
        out[have] = np.asarray(M[rows[have]], dtype=np.float64)
    return out, have


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held-out', default='xatlas_hek293t')
    p.add_argument('--sources', default='xatlas_hct116,replogle_k562_gwps')
    p.add_argument('--gammas', default='1,2,3')
    p.add_argument('--weights', default='0.0,0.1,0.2,0.3,0.5,0.7,1.0')
    a = p.parse_args()
    sources = a.sources.split(',')
    with np.load(DATA_ROOT / 'submissions/20260912_deseq_confident/effects/A.npz',
                 allow_pickle=True) as f:
        panel = [str(x) for x in f['targets']]

    H, htargets = _corpus(a.held_out)
    truth, have_truth = panel_rows(H, htargets, panel)
    # keep only genes the held-out screen and every source actually measured
    measured = np.asarray(H).any(axis=0)
    per_source = []
    for s in sources:
        M, t = _corpus(s)
        measured &= np.asarray(M).any(axis=0)
        per_source.append(panel_rows(M, t, panel))
    print(f'held out {a.held_out}; sources {sources}; {int(have_truth.sum())}/{len(panel)} panel '
          f'targets in truth; {int(measured.sum())} commonly measured genes')

    truth = truth[:, measured]
    base_stack = [x[0][:, measured] for x in per_source]
    base_have = np.array([x[1] for x in per_source])
    counts = base_have.sum(axis=0)
    base = np.sum(base_stack, axis=0) / np.maximum(counts, 1)[:, None]

    keep = have_truth & (counts > 0) & (np.abs(truth).sum(axis=1) > 0)
    print(f'scoring {int(keep.sum())} targets\n')

    def cosine(P):
        u, v = P[keep], truth[keep]
        num = np.einsum('pg,pg->p', u, v)
        den = np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1)
        ok = den > 0
        return float((num[ok] / den[ok]).mean())

    cb = cosine(base)
    print(f'{"arm":40s} {"cosine":>9s}   {"vs base":>9s}')
    print(f'{"per-target transfer (SHIPPED)":40s} {cb:+9.4f}   {"":>9s}')
    best = (cb, None)
    for gamma in [float(g) for g in a.gammas.split(',')]:
        pooled, have = pooled_effects(panel, sources, gamma=gamma)
        pooled = pooled[:, measured]
        for w in [float(x) for x in a.weights.split(',')]:
            P = blend(base, pooled, have & (counts > 0), w)
            c = cosine(P)
            tag = f'pool g{gamma:g} blend {w:.2f}*per-target'
            print(f'{tag:40s} {c:+9.4f}   {c - cb:+9.4f}')
            if c > best[0]:
                best = (c, (gamma, w))
    print(f'\nBEST {best[0]:+.4f} at gamma/weight {best[1]}  (base {cb:+.4f}, '
          f'relative {100*(best[0]-cb)/max(abs(cb),1e-9):+.1f}%)')
