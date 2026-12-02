"""Leak-free v3 (u-mix) entry-model predictions for a fixture bundle (10-31, generator comparison Layer 2; JOURNAL 10-31
14:33). Production's v3 exactly as `entry_model_abc.py` runs it (lam 2, tau 0.1, 400 steps, seeds 0-2, features in
3,000-gene blocks z-scored with the first block's statistics), except that the fixture's own screens are out of every
host AND source, with the same held-out sets as `fixture_v7_predictions.py` (H1: vcc2025_h1_full only, as vm1_h1w;
HepG2: both Nadig screens, family/lab rule from nadig_hepg2; RPE1: replogle_rpe1). The destination profile is the
bundle's (visible) controls. Writes <out>/<L>.npz: targets (bundle order), genes (axis), pred (mean of unit seeds).
    VCC_CHALLENGE_DIR=<bundle> fixture_v3_predictions.py <fixture_key> <letter> <out_dir>
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import json
import sys
import time

import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from xcontext_entry_model_v2 import expr_profile, features, standardise  # noqa: E402
from xcontext_entry_model_v3 import build_training, train  # noqa: E402
from xcontext_gate import Corpus, unit  # noqa: E402

HELD = {'H1': (None, frozenset({'vcc2025_h1_full'})),
        'HEPG2': ('nadig_hepg2', frozenset({'nadig_hepg2', 'nadig_jurkat'})),
        'RPE1': ('replogle_rpe1', frozenset({'replogle_rpe1'}))}


def main(key, letter, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    t0 = time.time()
    c = Corpus(DATA_ROOT / 'corpus_xctx')
    axis = challenge.axis()
    genes = np.arange(len(axis))
    dest, forbidden = HELD[key]
    srcs = ([s for s in c.allowed_sources(dest) if s not in forbidden] if dest is not None
            else [s for s in c.screens if s not in forbidden])
    hosts = [s for s in c.screens if s not in forbidden and (ATLAS / s / 'controls.npz').exists()
             and expr_profile(s, np.arange(10)) is not None]
    print(f'== v3 for {key}: {len(hosts)} hosts, {len(srcs)} sources; out {sorted(forbidden)}', flush=True)
    blocks = build_training(c, dest, srcs, hosts, 200, 4000, np.random.default_rng(0), dev)
    models = []
    for seed in (0, 1, 2):
        m = train(blocks, blocks[0][1].shape[-1], 2.0, 0.1, 400, 64, 1e-3, dev, seed)
        m.eval()
        models.append(m)
    del blocks
    torch.cuda.empty_cache()
    x = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{letter}.h5ad').X, dtype=np.float64)
    ex = np.log1p(np.asarray(x.sum(axis=0)).ravel() * 5e4 / max(float(x.sum()), 1.0))
    src_expr = {s: expr_profile(s, genes) for s in srcs}
    targets = list(challenge.panel())
    pred = np.zeros((3, len(targets), len(genes)), dtype=np.float32)
    stats = None
    for g0 in range(0, len(genes), 3000):
        gs = genes[g0:g0 + 3000]
        Xb, ti = features(c, letter, srcs, targets, gs, ex[gs], {k: (v[gs] if v is not None else None) for k, v in src_expr.items()})
        Xb, stats = standardise(Xb, stats)
        with torch.no_grad():
            X = torch.from_numpy(Xb).to(dev)
            for k, m in enumerate(models):
                pred[k][np.ix_(ti, gs)] = m(X).cpu().numpy().reshape(len(ti), len(gs))
        del X
    P = unit(pred.astype(np.float64)).mean(axis=0)
    np.savez_compressed(out / f'{letter}.npz', targets=np.array(targets), genes=np.asarray(axis).astype(str), pred=P.astype(np.float32))
    covered = int((np.linalg.norm(P, axis=1) > 0).sum())
    seed_r = [float(np.mean(np.einsum('ij,ij->i', unit(pred[0].astype(np.float64)), unit(pred[k].astype(np.float64)))))
              for k in (1, 2)]
    meta = {'key': key, 'letter': letter, 'held_out_dest': dest, 'forbidden': sorted(forbidden), 'hosts': hosts,
            'sources': srcs, 'targets': len(targets), 'covered': covered, 'seed_cosine_vs_seed0': seed_r,
            'seconds': round(time.time() - t0)}
    (out / f'{letter}.json').write_text(json.dumps(meta, indent=1))
    print(json.dumps({k: v for k, v in meta.items() if k not in ('hosts', 'sources')}), flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:4])
