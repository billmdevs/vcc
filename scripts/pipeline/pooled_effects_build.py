"""Write pooled-moment effects (`bulk_lfc`) for a fixture or the challenge contexts.

The per-cell head (`lfc`) is copied unchanged from an existing effects file; only the
group-sum effect is new. `bulk_lfc` is the log2 ratio of the fused pooled-space prediction,
applied additively in the context's own log1p(TS * share) space and floored at zero, to the
context's control share -- exactly what the carrier emitter reconstructs from it.

  fixture mode:   --fixture DIR --incumbent EFFECTS.npz --out OUT.npz
  challenge mode: --incumbent-dir DIR_WITH_A/B/C.npz --out-dir DIR
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26 import pooled_fusion
from vcc26.pooled_fusion import agreement, apply_to_context, fuse, load_source

DATA = DATA_ROOT


def parse_weights(text):
    return {k: float(v) for k, v in (x.split(':') for x in text.split(','))}


def control_share(counts):
    pooled = np.asarray(sp.csr_matrix(counts).sum(axis=0)).ravel().astype(np.float64)
    return pooled / pooled.sum()


def bulk_for(targets, genes, share, weights, prior, center, gamma):
    sources = [load_source(n, targets, genes, prior=prior, center=center) for n in weights if weights[n] > 0]
    fused, den = fuse(sources, weights, len(targets), len(genes))
    if gamma > 0:
        A = np.nan_to_num(agreement(sources, len(targets)), nan=0.0)
        norms = np.linalg.norm(fused, axis=1)
        amp = np.clip(A, 0, None) ** gamma
        live = norms > 0
        # Per-target amplitude proportional to agreement, energy preserved over the panel.
        scale = np.zeros(len(targets))
        scale[live] = amp[live] / norms[live]
        target_energy = float((norms[live] ** 2).sum())
        got = float(((scale[live] * norms[live]) ** 2).sum())
        if got > 0:
            scale *= np.sqrt(target_energy / got)
        fused = fused * scale[:, None]
    if pooled_fusion.SPACE['kind'] == 'ratio':
        return np.where(share[None, :] > 0, fused, 0.0), den
    q = apply_to_context(share, fused, 1.0)
    with np.errstate(divide='ignore', invalid='ignore'):
        bulk = np.where(share[None, :] > 0, np.log2(q / share[None, :]), 0.0)
    return np.nan_to_num(bulk, nan=0.0, posinf=0.0, neginf=0.0), den


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--weights', default='replogle_k562_gwps:1,orion_hct116:1,orion_hek293t:1')
    p.add_argument('--prior', type=float, default=1e5)
    p.add_argument('--center', type=int, default=1)
    p.add_argument('--gamma', type=float, default=0.0)
    p.add_argument('--space', choices=['pooled', 'ratio'], default='pooled')
    p.add_argument('--eps-cpm', type=float, default=1.0)
    p.add_argument('--fixture', type=Path)
    p.add_argument('--incumbent', type=Path)
    p.add_argument('--out', type=Path)
    p.add_argument('--incumbent-dir', type=Path)
    p.add_argument('--out-dir', type=Path)
    a = p.parse_args()
    weights = parse_weights(a.weights)
    pooled_fusion.SPACE.update(kind=a.space, eps_cpm=a.eps_cpm)
    meta = {'space': a.space, 'eps_cpm': a.eps_cpm, 'weights': weights, 'prior': a.prior, 'center': a.center, 'gamma': a.gamma}
    if a.fixture:
        with np.load(a.incumbent) as f:
            targets, genes, lfc = f['targets'].astype(str), f['genes'].astype(str), f['lfc']
        vis = ad.read_h5ad(a.fixture / 'visible.h5ad')
        if list(vis.var_names) != list(genes):
            raise ValueError('fixture axis differs from the incumbent effects')
        # The atlases live on the challenge axis; a fixture may not. Compute there and map back.
        axis = pd.read_csv(DATA / 'challenge2026/gene_names.csv').iloc[:, 0].astype(str).to_numpy()
        pos = {g: i for i, g in enumerate(axis)}
        idx = np.array([pos.get(g, -1) for g in genes])
        ok = idx >= 0
        share_f = control_share(vis.X)
        share = np.zeros(len(axis))
        share[idx[ok]] = share_f[ok]
        share /= share.sum()
        bulk_g, den = bulk_for(targets, axis, share, weights, a.prior, bool(a.center), a.gamma)
        bulk = np.zeros((len(targets), len(genes)))
        bulk[:, ok] = bulk_g[:, idx[ok]]
        np.savez_compressed(a.out, targets=targets, genes=genes, lfc=lfc, bulk_lfc=bulk)
        meta['covered'] = int((den.sum(axis=1) > 0).sum())
        a.out.with_suffix('.json').write_text(json.dumps(meta, indent=1))
        print(f'wrote {a.out}: {meta["covered"]}/{len(targets)} targets covered', flush=True)
        return
    a.out_dir.mkdir(parents=True, exist_ok=True)
    for ctx in 'ABC':
        with np.load(a.incumbent_dir / f'{ctx}.npz') as f:
            targets, genes = f['targets'].astype(str), f['genes'].astype(str)
        controls = ad.read_h5ad(DATA / f'challenge2026/context_{ctx}.h5ad')
        if list(controls.var_names) != list(genes):
            raise ValueError('control axis differs from the incumbent effects')
        share = control_share(controls.X)
        bulk, den = bulk_for(targets, genes, share, weights, a.prior, bool(a.center), a.gamma)
        np.savez_compressed(a.out_dir / f'{ctx}.npz', targets=targets, genes=genes, bulk_lfc=bulk)
        meta[f'covered_{ctx}'] = int((den.sum(axis=1) > 0).sum())
        print(f'{ctx}: {meta[f"covered_{ctx}"]}/{len(targets)} targets covered', flush=True)
    (a.out_dir / 'config.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
