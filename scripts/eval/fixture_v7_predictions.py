"""VM1 (10-22): leak-free v7 predictions for the DE fixtures' targets, conditioned on each fixture's visible controls.

v7 = production's END model (`entry_model_abc.py --v7`: v5 features + the DepMap co-dependency columns, no production
rows, unweighted losses, lam 2, tau 0.1, 400 steps x seeds 0,1,2), trained as `xcontext_entry_model_v6.
heldout_predictions` trains for a held-out corpus destination, with the fixture's screens out of every host AND every
source: H1 -> the H1 family (vcc2025_h1_full, whitehead_h1); HepG2 / Jurkat -> both Nadig screens (one study, as the
DE harness drops them). The destination profile (expression share, log expression, control PCs) comes from the
fixture's VISIBLE controls, mapped onto the challenge axis. Writes <out>/<ctx>.npz: targets, genes (challenge axis),
pred = mean of the seeds' unit predictions (rows the corpus does not cover are 0).

    python scripts/eval/fixture_v7_predictions.py --ctx H1,HEPG2,JURKAT
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys
import time

import numpy as np
import scipy.sparse as sp
import torch

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from xcontext_entry_model_v2 import expr_profile  # noqa: E402
from xcontext_entry_model_v5 import destination  # noqa: E402
from xcontext_entry_model_v6 import build_training, predict, train  # noqa: E402
from xcontext_gate import Corpus, unit  # noqa: E402
import de_calibration_experiment as dc  # noqa: E402

OUT = DATA_ROOT / 'campaign/20261023/vm1'
# held-out destination (for build_training's family / lab rule) and every screen kept out of hosts and sources
# 'H1W' (10-22 parity diagnostic): the H1 fixture with ONLY the evaluated screen out -- whitehead_h1 (same line, other lab)
# allowed as host and source, as the H1 DE head allows it (no held-out family rule: dest None)
FIXTURE_OF = {'H1W': 'H1'}
HELD = {'H1W': (None, frozenset({'vcc2025_h1_full'})),
        'H1': ('vcc2025_h1_full', frozenset({'vcc2025_h1_full', 'whitehead_h1'})),
        'HEPG2': ('nadig_hepg2', frozenset({'nadig_hepg2', 'nadig_jurkat'})),
        'JURKAT': ('nadig_jurkat', frozenset({'nadig_hepg2', 'nadig_jurkat'})),
        'JURKAT32': ('nadig_jurkat', frozenset({'nadig_hepg2', 'nadig_jurkat'})),
        # VMLG extra views (10-22): the fixture's own family out of hosts and sources
        'RPE1': ('replogle_rpe1', frozenset({'replogle_rpe1'})),
        # SR-EF (10-23): U-87 MG is in no corpus screen; nothing held out
        'U87MG_F0': (None, frozenset()), 'U87MG_F1': (None, frozenset()),
        # THP-1 D proxy (10-24): in no corpus screen; nothing held out
        'THP1_R1': (None, frozenset()), 'THP1_R2': (None, frozenset()),
        # HEK293T robustness (10-24): the Orion lab out of hosts and sources, as DC2's model_HEK293T fold
        'HEK293T': ('orion_hek293t', frozenset({'orion_hek293t', 'orion_hct116'})),
        'K562': ('replogle_k562_gwps', frozenset({'replogle_k562_gwps', 'replogle_k562_essential',
                                                  'viperturb_k562_filtered'}))}


def fixture_counts_on_axis(ctx):
    """The fixture's visible control counts placed on the challenge axis (genes the fixture lacks are 0)."""
    targets, genes, counts = dc.fixture(ctx)
    axis = challenge.axis()
    apos = {g: i for i, g in enumerate(axis)}
    keep = np.array([g in apos for g in genes])
    cols = np.array([apos[g] for g in genes[keep]])
    sub = sp.csr_matrix(counts)[:, np.flatnonzero(keep)].tocoo()
    on_axis = sp.csr_matrix((sub.data, (sub.row, cols[sub.col])), shape=(counts.shape[0], len(axis)))
    return targets, on_axis, int(keep.sum())


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--ctx', default='H1,HEPG2,JURKAT')
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--seeds', default='0,1,2')
    p.add_argument('--steps', type=int, default=400)
    p.add_argument('--out', type=Path, default=OUT)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    c = Corpus(a.corpus)
    axis = challenge.axis()
    seeds = tuple(int(x) for x in a.seeds.split(','))
    all_hosts = [s for s in c.screens
                 if (ATLAS / s / 'controls.npz').exists() and expr_profile(s, np.arange(10)) is not None]
    models_by_key = {}
    cfg = a.out / 'config.json'
    meta = json.loads(cfg.read_text()) if cfg.exists() else {}          # keep earlier contexts' records
    for ctx in a.ctx.split(','):
        t0 = time.time()
        dest, forbidden = HELD[ctx]
        srcs = ([s for s in c.allowed_sources(dest) if s not in forbidden] if dest is not None
                else [s for s in c.screens if s not in forbidden])
        hosts = [s for s in all_hosts if s not in forbidden]
        key = forbidden
        if key not in models_by_key:                     # same forbidden set -> same hosts and sources (HepG2 / Jurkat)
            print(f'== training v7 for {ctx}: hosts {hosts}; sources {srcs}', flush=True)
            blocks = build_training(c, dest, srcs, hosts, 200, 4000, np.random.default_rng(0), dev, codep=True,
                                    use_prod=False, weighted=False)
            models_by_key[key] = [train(blocks, 2.0, 0.1, a.steps, 64, 1e-3, dev, s) for s in seeds]
            del blocks
            torch.cuda.empty_cache()
        fx = FIXTURE_OF.get(ctx, ctx)
        targets, counts_axis, n_genes_mapped = fixture_counts_on_axis(fx)
        dst = destination(counts_axis)
        P = predict(c, srcs, targets, np.arange(len(axis)), dst, None, models_by_key[key], dev, codep=True)
        Pm = unit(P.astype(np.float64)).mean(axis=0)
        covered = int((np.linalg.norm(Pm, axis=1) > 0).sum())
        seed_r = [float(np.mean(np.einsum('ij,ij->i', unit(P[0].astype(np.float64)), unit(P[k].astype(np.float64)))))
                  for k in range(1, len(seeds))]
        np.savez_compressed(a.out / f'{fx}.npz', targets=np.array(targets).astype(str), genes=np.asarray(axis).astype(str),
                            pred=Pm.astype(np.float32))
        meta[ctx] = {'held_out_dest': dest, 'forbidden': sorted(forbidden), 'sources': srcs, 'hosts': hosts,
                     'targets': len(targets), 'covered': covered, 'fixture_genes_on_axis': n_genes_mapped,
                     'seed_cosine_vs_seed0': seed_r, 'seconds': round(time.time() - t0)}
        print(ctx, json.dumps({k: v for k, v in meta[ctx].items() if k not in ('sources', 'hosts')}), flush=True)
        (a.out / 'config.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
