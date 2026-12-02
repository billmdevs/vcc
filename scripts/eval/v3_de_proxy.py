"""DE-channel proxy for the v3 entry model: per-gene SIGN accuracy on reproducibly responding entries.

fid / reach / jac / nmae are per-gene and absolute; the field's spread on fid is a sign-accuracy spread (raw fid: ours
0.519-0.526, cqawesome 0.539, Illumina 0.564). On each held-out destination the reproducible entries are those where
both independent halves move the same way and each exceeds the destination's 99th percentile of |half| -- what a
Wilcoxon call would find at depth. Compares BREADTH's plain weighted fusion, the model (cached by
`panel_screen_v3.py`) and their unit blends. Not a board estimate: a direction check before a DE head is built.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import sys

import numpy as np

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from xcontext_entry_model_v3 import BREADTH_W  # noqa: E402
from xcontext_gate import Corpus, fuse, unit  # noqa: E402


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--cache', type=Path, default=DATA_ROOT / 'campaign/20261018/v3_preds')
    p.add_argument('--q', type=float, default=0.99)
    a = p.parse_args()
    c = Corpus(a.corpus)
    pset = set(challenge.panel())
    out = []
    for f in sorted(x for x in a.cache.glob('*_lam2_s012.npz') if '_resp' not in x.name and '_steps' not in x.name):
        d = f.name.split('_lam')[0]
        z = np.load(f)
        targets = list(z['targets'].astype(str))
        Pm = z['pred'].astype(np.float64)
        gd = np.flatnonzero(c.mask(d))
        A, B = c.halves(d, targets, gd)
        t = np.quantile(np.abs(np.concatenate([A.ravel(), B.ravel()])), a.q)
        rel = (np.sign(A) == np.sign(B)) & (np.abs(A) > t) & (np.abs(B) > t)
        T = np.sign(A)
        Fb, nzb, _ = fuse(c, d, targets, gd, weights={s: BREADTH_W.get(s, 0.0) for s in c.allowed_sources(d)})
        ens = unit(Pm).mean(axis=0)
        arms = {'BREADTH fusion': Fb, 'model s0': Pm[0], 'ens3': ens}
        for w in (0.3, 0.5, 0.7):
            arms[f'BREADTH+{w:g} ens3'] = (1 - w) * unit(Fb) + w * unit(ens)
        row = {'dest': d, 'n_entries': int(rel.sum())}
        for name, P in arms.items():
            m = rel & (P != 0)
            row[name] = float((np.sign(P[m]) == T[m]).mean())
        out.append(row)
        print(f"{d:22s} reproducible entries {row['n_entries']:6d} | " +
              ' | '.join(f'{k} {v:.4f}' for k, v in row.items() if k not in ('dest', 'n_entries')), flush=True)
    if len(out) > 1:
        keys = [k for k in out[0] if k not in ('dest', 'n_entries')]
        print('mean   ' + ' | '.join(f'{k} {np.mean([r[k] for r in out]):.4f}' for k in keys))


if __name__ == '__main__':
    main()
