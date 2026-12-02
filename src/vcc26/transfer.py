"""Transfer primitives: source effects, their combination, neighbouring-gene knockdown.

Effects are log2 multipliers on a context's control composition, realized in scored
space by vcc26.atlas.realize. Sources are atlas screens. Nothing here reads the target
context except its control composition, which the challenge provides.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl

DATA = DATA_ROOT
BINS = np.array([0, 1000, 2000, 5000, 10000, 50000, 100001])


def source_lfc(screen, targets, gene_idx, prior_cells=5.0, min_cells=50):
    """Source log2 ratios on the given axis columns and which targets the source measured."""
    present = np.array([screen.cells.get(t, 0) >= min_cells for t in targets])
    lfc = np.zeros((len(targets), len(gene_idx)))
    if present.any():
        rows = np.flatnonzero(present)
        lfc[rows] = screen.log_ratio([targets[i] for i in rows], gene_idx, prior_cells=prior_cells)
        lfc[:, ~screen.measured[gene_idx]] = 0.0
    return lfc, present


def noise_model(screen, gene_idx, n_targets=2000, prior_cells=5.0, min_cells=50, seed=0, chunk=500):
    """Per-gene sampling scale k (variance = k / cells) and prior effect variance tau2.

    k comes from split-half differences, which are unbiased for sampling variance; the
    median of a chi-square(1) draw is 0.4549. tau2 is the across-target effect variance
    left after removing that noise, assuming effects centre on zero.
    """
    from vcc26.atlas import CONTROL
    eligible = [t for t in screen.targets.target if t != CONTROL and screen.cells[t] >= min_cells]
    sample = list(np.random.default_rng(seed).choice(eligible, size=min(n_targets, len(eligible)), replace=False))
    scaled, squares, noise = [], [], []
    for start in range(0, len(sample), chunk):
        part = sample[start:start + chunk]
        full, a, b = screen.log_ratio_halves(part, gene_idx, prior_cells)
        cells = screen.cells.loc[part].to_numpy(dtype=np.float64)[:, None]
        scaled.append((a - b) ** 2 / 4.0 * cells)
        squares.append(full ** 2)
    scaled, squares = np.concatenate(scaled), np.concatenate(squares)
    cells = screen.cells.loc[sample].to_numpy(dtype=np.float64)[:, None]
    k = np.median(scaled, axis=0) / 0.4549
    tau2 = np.maximum(squares.mean(axis=0) - (k[None, :] / cells).mean(axis=0), 1e-6)
    return k, tau2


def shrink_lfc(lfc, screen, targets, model):
    """Posterior-mean shrinkage of a source's effects: tau2 / (tau2 + k / cells)."""
    k, tau2 = model
    cells = np.array([screen.cells.get(t, 0) for t in targets], dtype=np.float64)[:, None]
    return lfc * (tau2[None, :] / (tau2[None, :] + k[None, :] / np.maximum(cells, 1.0)))


def combine(lfcs, presents, weights=None, mode='mean'):
    """Weighted mean over sources that measured each target; 'agree' zeroes sign conflicts."""
    stack = np.stack(lfcs)
    w = np.stack([p.astype(float) for p in presents])
    if weights is not None:
        w = w * np.asarray(weights, dtype=float)[:, None]
    total = w.sum(axis=0)
    mean = np.einsum('st,stg->tg', w, stack) / np.maximum(total, 1e-12)[:, None]
    if mode == 'agree':
        active = (w > 0)[:, :, None]
        n = active.sum(axis=0)
        agree = (((stack > 0) & active).sum(axis=0) == n) | (((stack < 0) & active).sum(axis=0) == n) | (n < 2)
        mean = np.where(agree, mean, 0.0)
    elif mode != 'mean':
        raise ValueError(mode)
    return mean, total > 0


def tss_table():
    g = pd.read_csv(DATA / 'raw/annotation/ensembl110_genes.tsv', sep='\t', dtype={'chrom': str})
    g = g.assign(noncoding=g.biotype != 'protein_coding').sort_values(['gene_name', 'noncoding'])
    return g.drop_duplicates('gene_name').set_index('gene_name')[['chrom', 'tss', 'strand']]


def neighbor_pairs(targets, gene_names, tss, window=100000):
    """Rows (target index, gene column, |TSS distance|) for genes within window, target excluded."""
    gene_names = np.asarray(gene_names, dtype=object)
    genes = pd.DataFrame({'col': np.arange(len(gene_names)), 'name': gene_names})
    genes = genes[genes.name.isin(tss.index)]
    genes = genes.assign(chrom=tss.loc[genes.name, 'chrom'].to_numpy(), pos=tss.loc[genes.name, 'tss'].to_numpy())
    tg = pd.DataFrame({'row': np.arange(len(targets)), 'name': list(targets)})
    tg = tg[tg.name.isin(tss.index)]
    tg = tg.assign(chrom=tss.loc[tg.name, 'chrom'].to_numpy(), pos=tss.loc[tg.name, 'tss'].to_numpy())
    out = []
    for chrom, gg in genes.groupby('chrom'):
        tt = tg[tg.chrom == chrom]
        if tt.empty:
            continue
        gg = gg.sort_values('pos')
        pos, cols, names = gg.pos.to_numpy(), gg.col.to_numpy(), gg.name.to_numpy()
        lo = np.searchsorted(pos, tt.pos.to_numpy() - window)
        hi = np.searchsorted(pos, tt.pos.to_numpy() + window)
        for r, name, p, a, b in zip(tt.row, tt.name, tt.pos, lo, hi):
            keep = names[a:b] != name
            if keep.any():
                out.append(np.column_stack([np.full(keep.sum(), r), cols[a:b][keep], np.abs(pos[a:b][keep] - p)]))
    return np.concatenate(out).astype(np.int64) if out else np.zeros((0, 3), np.int64)


def neighbor_bins(signature_names, tss):
    """Median source log2 fold change per TSS-distance bin, from DE signature tables."""
    frames = []
    names = tss.index.to_numpy()
    for name in signature_names:
        lf = pl.scan_parquet(DATA / f'signatures/{name}.de.parquet')
        targets = lf.select('target').unique().collect()['target'].to_list()
        pairs = neighbor_pairs(targets, names, tss)
        table = pl.DataFrame({'target': np.asarray(targets, dtype=object)[pairs[:, 0]].astype(str),
                              'gene': names[pairs[:, 1]].astype(str), 'distance': pairs[:, 2]})
        frames.append(lf.join(table.lazy(), on=['target', 'gene']).select('distance', 'log2_fold_change').collect())
    joined = pl.concat(frames).to_pandas()
    joined['bin'] = np.digitize(joined.distance, BINS[1:-1])
    return joined.groupby('bin').log2_fold_change.median().reindex(range(len(BINS) - 1)).fillna(0.0).to_numpy()


def neighbor_lfc(targets, gene_names, tss, bins_lfc, window=100000):
    pairs = neighbor_pairs(targets, gene_names, tss, window)
    out = np.zeros((len(targets), len(gene_names)))
    if len(pairs):
        out[pairs[:, 0], pairs[:, 1]] = np.asarray(bins_lfc)[np.digitize(pairs[:, 2], BINS[1:-1])]
    return out
