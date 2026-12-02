"""Convert X-Atlas/Orion parquet shards into cell-load h5ad on the challenge gene axis.

Orion is the only local corpus with all three properties a State run needs: real cells
(8.0M across two lines), a genome-wide perturbation vocabulary (~18,200 targets, covering
300/300 challenge targets in HCT116 and 298/300 in HEK293T), and a gene axis covering 97.7%
of the 18,533 scored genes. The demo subsets this campaign trained on first had 184
perturbations and 0/300 coverage, which is why that run measured nothing useful.

Each parquet row is one cell carrying two sparse list columns, `gene_token_id` and
`gene_expression`, indexing Orion's 38,606-token metadata. Those tokens are mapped onto the
challenge axis by gene symbol and the rest dropped, so the emitted matrix is already in the
space the scorer uses and no later realignment can silently transpose it.

MEMORY: the first version of this script called `.to_list()` on the list columns, which boxes
every count as a Python int (28 bytes against 4), ~5x overhead held for the whole split. Two
concurrent splits reached 43 GB RSS in 140 seconds and would have been OOM-killed. Everything
here stays in Arrow/numpy: explode once per shard, map tokens with a vectorised lookup, build
that shard's CSR from flat (row, col, value) arrays, and keep only the compact blocks. Peak
footprint is one shard, not the corpus. Run one split at a time.

Subsampling is per perturbation rather than uniform: the point is vocabulary breadth, and a
uniform draw would spend the budget on the few targets with the most cells. `Non-Targeting`
is kept far deeper, because the zero-shot task predicts a held-out cell type *from its
controls* -- those cells are the model's only view of a context it has never seen.

Licence: Orion is CC-BY-NC-SA-4.0. Non-commercial use, disclosed.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse
import glob

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

DATA = DATA_ROOT
ORION = DATA / 'raw/xatlas_orion'
CONTROL = 'Non-Targeting'

# cell-load reads X and passes it through untouched unless `downsample` is set: the
# expm1 -> rint -> binomial -> log1p round trip in `_maybe_downsample_counts` is gated on
# that, so what matters is the magnitude of the log1p scale, not reproducing Arc's exact
# per-cell spread. Arc's working subsets sit at expm1 row sums near 14,000 (max log value
# 5.8-6.7); normalising to Orion's own 18,051 median put us at 7.938, roughly 4x hot in
# linear terms. Their residual CV of ~0.06 comes from something upstream of the gene subset
# that cannot be reconstructed here -- normalise-then-subset lands at CV 0.049 and mean
# 10,664 -- and it does not matter to a loader that does not rescale.
TARGET_SUM = 14_000.0


def token_map(axis):
    """Orion gene_token_id -> index on the challenge axis, for tokens we can place."""
    meta = pl.read_parquet(ORION / 'metadata/gene_metadata.parquet')
    position = {g: i for i, g in enumerate(axis)}
    tok = meta['gene_token_id'].to_numpy()
    out = np.full(int(tok.max()) + 1, -1, dtype=np.int32)
    for t, g in zip(tok, meta['gene_name'].cast(str).to_list()):
        j = position.get(g)
        if j is not None:
            out[t] = j
    return out


def shard_block(frame, lut, n_genes):
    """One shard's kept rows as an int32 CSR on the challenge axis, fully vectorised."""
    n = frame.height
    flat = frame.select(['gene_token_id', 'gene_expression']).with_row_index('r')
    flat = flat.explode(['gene_token_id', 'gene_expression'])
    r = flat['r'].to_numpy()
    col = lut[flat['gene_token_id'].to_numpy()]
    val = flat['gene_expression'].to_numpy()
    ok = col >= 0
    block = sp.coo_matrix((val[ok], (r[ok], col[ok])), shape=(n, n_genes))
    block = block.tocsr()
    block.sum_duplicates()          # duplicate gene symbols collapse onto one column
    block.data = np.rint(block.data).astype(np.int32)
    return block


def convert(split, per_target, controls, out_path, axis, limit_files=None):
    lut = token_map(axis)
    files = sorted(glob.glob(str(ORION / f'data/{split}_*.parquet')))
    if limit_files:
        files = files[:limit_files]
    taken, blocks, obs_t, obs_b = {}, [], [], []
    kept = 0
    for n, path in enumerate(files):
        frame = pl.read_parquet(path, columns=['gene_token_id', 'gene_expression',
                                               'gene_target', 'sample', 'pass_guide_filter'])
        frame = frame.filter(pl.col('pass_guide_filter') == 1)
        tg = frame['gene_target'].cast(str).to_numpy()
        # Decide which rows survive the per-target budget before exploding anything.
        keep = np.zeros(len(tg), dtype=bool)
        for i, target in enumerate(tg):
            budget = controls if target == CONTROL else per_target
            if taken.get(target, 0) < budget:
                keep[i] = True
                taken[target] = taken.get(target, 0) + 1
        if not keep.any():
            continue
        frame = frame.filter(pl.Series(keep))
        blocks.append(shard_block(frame, lut, len(axis)))
        obs_t.append(tg[keep])
        obs_b.append(frame['sample'].cast(str).to_numpy())
        kept += int(keep.sum())
        print(f'  [{split}] {n + 1}/{len(files)} shards, {kept:,} cells, '
              f'{len(taken):,} targets', flush=True)
    if not kept:
        raise SystemExit(f'{split}: no cells survived')
    X = sp.vstack(blocks, format='csr', dtype=np.float32)
    # cell-load's `is_log1p` defaults to True and calls np.log1p on what it reads, so the
    # file must already be normalize_total + log1p. Arc's own working subsets sit at expm1
    # row sums of 13,321-13,989 with CV 0.025-0.063 -- a median library size, not a fixed
    # target -- so this reproduces `normalize_total(target_sum=None)` rather than guessing a
    # constant. Writing raw counts here trains the model on log1p(raw), which is the same
    # class of silent scale mismatch that disqualified competition_train.h5 on 2026-09-12.
    counts = np.asarray(X.sum(axis=1)).ravel()
    X = sp.diags((TARGET_SUM / np.maximum(counts, 1e-9)).astype(np.float64)) @ X
    X = X.tocsr()
    X.data = np.log1p(X.data).astype(np.float32)
    print(f'  [{split}] normalize_total to {TARGET_SUM:,.0f} then log1p; '
          f'max value {X.data.max():.3f} (Arc reference 5.8-6.7)', flush=True)
    obs = pd.DataFrame({'target_gene': np.concatenate(obs_t),
                        'batch_var': np.concatenate(obs_b)})
    obs['cell_type'] = split.lower()
    obs.index = [f'{split}_{i}' for i in range(kept)]
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(axis, name=None)))
    adata.write_h5ad(out_path, compression='gzip')
    print(f'  wrote {out_path}  cells {kept:,}  targets {len(taken):,}  nnz {X.nnz:,}',
          flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--splits', default='HCT116')
    p.add_argument('--per-target', type=int, default=12)
    p.add_argument('--controls', type=int, default=20000)
    p.add_argument('--limit-files', type=int, default=None,
                   help='use only the first N shards per split, for a fast dry run')
    p.add_argument('--out', default=str(DATA / 'campaign/20260913/orion_pool'))
    a = p.parse_args()
    axis = pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for split in a.splits.split(','):
        convert(split, a.per_target, a.controls, out / f'{split.lower()}.h5ad', axis,
                a.limit_files)


if __name__ == '__main__':
    main()
