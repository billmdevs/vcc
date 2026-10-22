"""Held-out v6 predictions for every destination of the end-mix screen (`panel_screen_endw.py`), cached where it reads.

Targets are rebuilt exactly as the screen builds them (panel targets in the screen's own order, or own top-300
responders), keeping those with <A, B> > 0, so the cache's assert passes. Each destination's v6 trains on every allowed
host (destination family and lab excluded), 400 steps x 3 seeds, as v5's cached `_v5_lam2_s012` arm.

    python scripts/v6_heldout.py --tag v6a            # production rows + reliability weighting
    python scripts/v6_heldout.py --tag v6b --codep    # + DepMap co-dependency feature
"""
from __future__ import annotations

from pathlib import Path
import argparse
import sys
import time

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from panel_screen_endw import CLEAN, CONFIRM, LEAKY  # noqa: E402
from xcontext_entry_model_v2 import expr_profile  # noqa: E402
from xcontext_entry_model_v6 import heldout_predictions  # noqa: E402
from xcontext_gate import Corpus  # noqa: E402
from xcontext_rank_ceiling import responsive  # noqa: E402

CACHE = Path.home() / 'vcc-data/campaign/20261018/v3_preds'


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--tag', required=True)
    p.add_argument('--codep', action='store_true')
    p.add_argument('--no-prod', action='store_true', help='v7: leave production rows out of the features')
    p.add_argument('--no-weight', action='store_true', help='v7: unweighted losses (as v5)')
    p.add_argument('--kinds', default='panel,resp', help="'panel', 'resp' or both")
    p.add_argument('--corpus', type=Path, default=Path.home() / 'vcc-data/corpus_xctx')
    p.add_argument('--only', default='', help='comma-separated destinations (default: all of the screen)')
    a = p.parse_args()
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    c = Corpus(a.corpus)
    pset = set(challenge.panel())
    hosts = [s for s in c.screens if (ATLAS / s / 'controls.npz').exists() and expr_profile(s, np.arange(10)) is not None]
    plan = [(d, 'panel') for d in CLEAN + LEAKY] + list(CONFIRM)
    if a.only:
        keep = set(a.only.split(','))
        plan = [x for x in plan if x[0] in keep]
    plan = [x for x in plan if x[1] in a.kinds.split(',')]
    for d, kind in plan:
        pre = '' if kind == 'panel' else '_resp300'
        out = CACHE / f'{d}{pre}_{a.tag}_lam2_s012.npz'
        if out.exists():
            print(f'{d}{pre}: cached', flush=True)
            continue
        t0 = time.time()
        gd = np.flatnonzero(c.mask(d))
        cand = [t for t in c.rows(d) if t in pset] if kind == 'panel' else responsive(c, d, gd, 300)
        A, B = c.halves(d, cand, gd)
        e = np.einsum('ij,ij->i', A, B)
        targets = [t for t, ok in zip(cand, e > 0) if ok]
        print(f'{d}{pre}: {len(targets)} targets', flush=True)
        P, ns = heldout_predictions(c, d, targets, gd, hosts, dev, codep=a.codep, use_prod=not a.no_prod,
                                    weighted=not a.no_weight)
        np.savez_compressed(out, pred=P.astype(np.float32), targets=np.array(targets), n_sources=ns)
        print(f'{d}{pre}: wrote {out.name} ({time.time() - t0:.0f}s)', flush=True)


if __name__ == '__main__':
    main()
