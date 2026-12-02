"""Predict each challenge context's panel with the v3 entry model, for the pooled builder to mix in.

The model is `xcontext_entry_model_v3.py`'s, trained the same way but on EVERY control-bearing corpus context (there is
no held-out destination here; inside training, sources that are siblings of the training context stay blocked). For a
challenge context the features are the corpus sources' own responses to its targets plus how well each source's
expression matches the context's released control cells, z-scored on the context itself -- exactly the held-out
regime `panel_screen_v3.py` measured. Writes `<out>/<ctx>.npz` with targets, genes and `pred` (mean of the seeds' unit
predictions; rows no source covers are 0) on the challenge gene axis.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import os
import argparse
import json
import sys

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


def context_expr(ctx):
    """log1p CP-5e4 mean expression of a challenge context's released control cells (as `expr_profile`)."""
    x = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X, dtype=np.float64)
    tot = max(float(x.sum()), 1.0)
    return np.log1p(np.asarray(x.sum(axis=0)).ravel() * 5e4 / tot)


def v5_main(a, c, axis, hosts, srcs, seeds, dev):
    import xcontext_entry_model_v5 as v5
    blocks = v5.build_training(c, None, srcs, hosts, 200, 4000, np.random.default_rng(0), dev)
    models = [v5.train(blocks, a.lam, a.tau, a.steps, 64, 1e-3, dev, s) for s in seeds]
    del blocks
    torch.cuda.empty_cache()
    meta = {'model': 'v5', 'lam': a.lam, 'tau': a.tau, 'steps': a.steps, 'seeds': seeds, 'hosts': hosts,
            'sources': srcs, 'contexts': {}}
    genes = np.arange(len(axis))
    for ctx in (a.contexts or ''.join(challenge.contexts())):
        with np.load(a.incumbent_dir / f'{ctx}.npz') as f:
            targets, gnames = f['targets'].astype(str), f['genes'].astype(str)
        if len(gnames) != len(axis) or not (gnames == axis).all():
            raise ValueError(f'{ctx}: effects genes are not the challenge axis')
        counts = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X, dtype=np.float64)
        pred = v5.predict(c, srcs, list(targets), genes, v5.destination(counts), models, dev).astype(np.float64)
        P = unit(pred).mean(axis=0)
        np.savez_compressed(a.out_dir / f'{ctx}.npz', targets=targets, genes=gnames, pred=P.astype(np.float32))
        seed_r = [float(np.mean(np.einsum('ij,ij->i', unit(pred[0]), unit(pred[k])))) for k in range(1, len(seeds))]
        meta['contexts'][ctx] = {'covered_targets': int((np.linalg.norm(P, axis=1) > 0).sum()),
                                 'seed_cosine_vs_seed0': seed_r}
        print(ctx, json.dumps(meta['contexts'][ctx]), flush=True)
    (a.out_dir / 'config.json').write_text(json.dumps(meta, indent=1))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--incumbent-dir', type=Path, required=True, help='effects dir: <ctx>.npz with targets and genes')
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--contexts', default='')
    p.add_argument('--corpus', type=Path, default=Path(os.environ.get('VCC_CORPUS_DIR', DATA_ROOT / 'corpus_xctx')))
    p.add_argument('--lam', type=float, default=2.0)
    p.add_argument('--tau', type=float, default=0.1)
    p.add_argument('--steps', type=int, default=400)
    p.add_argument('--seeds', default='0,1,2')
    p.add_argument('--v5', action='store_true', help='`xcontext_entry_model_v5.py` (context- and noise-aware features, '
                                                     'scorer-aligned losses, whole-gene features)')
    p.add_argument('--v7', action='store_true', help='v7 = v5 + the DepMap co-dependency feature (no production rows, '
                                                     'unweighted losses; `xcontext_entry_model_v6.abc_predictions`). '
                                                     'Board 10-21 as the END model in place of v5: +0.00066 (r21a)')
    a = p.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    c = Corpus(a.corpus)
    axis = challenge.axis()
    hosts = [s for s in c.screens if (ATLAS / s / 'controls.npz').exists() and expr_profile(s, np.arange(10)) is not None]
    srcs = list(c.screens)
    seeds = [int(x) for x in a.seeds.split(',')]
    genes = np.arange(len(axis))
    if a.v7:
        from xcontext_entry_model_v6 import abc_predictions
        abc_predictions(c, a.contexts or ''.join(challenge.contexts()), a.incumbent_dir, a.out_dir, dev,
                        seeds=tuple(seeds), steps=a.steps, lam=a.lam, tau=a.tau, codep=True, use_prod=False,
                        weighted=False)
        return
    if a.v5:
        v5_main(a, c, axis, hosts, srcs, seeds, dev)
        return
    src_expr = {s: expr_profile(s, genes) for s in srcs}
    blocks = build_training(c, None, srcs, hosts, 200, 4000, np.random.default_rng(0), dev)
    models = []
    for seed in seeds:
        m = train(blocks, blocks[0][1].shape[-1], a.lam, a.tau, a.steps, 64, 1e-3, dev, seed)
        m.eval()
        models.append(m)
    del blocks
    torch.cuda.empty_cache()
    meta = {'lam': a.lam, 'tau': a.tau, 'steps': a.steps, 'seeds': seeds, 'hosts': hosts, 'sources': srcs,
            'contexts': {}}
    for ctx in (a.contexts or ''.join(challenge.contexts())):
        with np.load(a.incumbent_dir / f'{ctx}.npz') as f:
            targets, gnames = f['targets'].astype(str), f['genes'].astype(str)
        if len(gnames) != len(axis) or not (gnames == axis).all():
            raise ValueError(f'{ctx}: effects genes are not the challenge axis')
        ex = context_expr(ctx)
        pred = np.zeros((len(seeds), len(targets), len(genes)), dtype=np.float32)
        stats = None
        for g0 in range(0, len(genes), 3000):
            gs = genes[g0:g0 + 3000]
            Xb, ti = features(c, ctx, srcs, list(targets), gs, ex[gs],
                              {k: (v[gs] if v is not None else None) for k, v in src_expr.items()})
            Xb, stats = standardise(Xb, stats)
            with torch.no_grad():
                X = torch.from_numpy(Xb).to(dev)
                for k, m in enumerate(models):
                    pred[k][np.ix_(ti, gs)] = m(X).cpu().numpy().reshape(len(ti), len(gs))
            del X
        P = unit(pred.astype(np.float64)).mean(axis=0)
        np.savez_compressed(a.out_dir / f'{ctx}.npz', targets=targets, genes=gnames, pred=P.astype(np.float32))
        covered = int((np.linalg.norm(P, axis=1) > 0).sum())
        seed_r = [float(np.mean(np.einsum('ij,ij->i', unit(pred[0]), unit(pred[k])))) for k in range(1, len(seeds))]
        meta['contexts'][ctx] = {'covered_targets': covered, 'seed_cosine_vs_seed0': seed_r}
        print(ctx, json.dumps(meta['contexts'][ctx]), flush=True)
    (a.out_dir / 'config.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
