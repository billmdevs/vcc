"""Pseudobulk atlas: per-target summed counts in two random halves, on the challenge gene axis.

Summed counts are the competition's profile primitive, b = log1p(5e4 * P / sum P), so
cross-context comparisons and learned transfer built on this atlas are exact in the
scored space. Each screen is streamed in chunks and summed on the GPU. Every cell is
assigned to one of two halves from a seeded stream, which gives an unbiased noise
estimate. About RESERVOIR control cells are kept for covariance and generation, and
genes a screen did not measure are recorded in a mask. Chunks are compacted to the
challenge axis as int32 columns and float32 counts (exact for integer counts) to keep
host memory low.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import time

import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scipy.sparse as sp
import torch

from vcc26.provenance import cache_valid, complete, file_identity, stable_seed

DATA = DATA_ROOT
OUT = DATA / 'atlas'
CONTROL = 'non-targeting'
UNASSIGNED = 'unassigned'
RESERVOIR = 20000
SEED = 20260911


def axis():
    return pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()


def column(group, name):
    v = group[name]
    if isinstance(v, h5py.Group):
        if 'categories' in v:
            return np.asarray(pd.Categorical.from_codes(v['codes'][:], v['categories'].asstr()[:]).astype(str), dtype=object)
        raise ValueError(f'Unsupported encoding for {name}')
    legacy = group.get('__categories')
    if legacy is not None and name in legacy:
        return np.asarray(pd.Categorical.from_codes(v[:], legacy[name].asstr()[:]).astype(str), dtype=object)
    return v.asstr()[:] if v.dtype.kind in 'OS' else v[:]


def column_map(dataset_genes, genes):
    index = {g: i for i, g in enumerate(genes)}
    return np.array([index.get(str(g), -1) for g in dataset_genes], dtype=np.int64)


def normalize_label(label):
    if label is None:
        return UNASSIGNED
    return CONTROL if str(label).lower().replace('_', '-') == CONTROL else str(label)


def compact(indptr, indices, data):
    """Drop entries off the challenge axis; int32 columns and float32 counts."""
    indptr = np.asarray(indptr, dtype=np.int64)
    keep = indices >= 0
    if keep.all():
        return indptr, indices.astype(np.int32), data.astype(np.float32)
    running = np.concatenate([[0], np.cumsum(keep, dtype=np.int32)])
    return running[indptr].astype(np.int64), indices[keep].astype(np.int32), data[keep].astype(np.float32)


# Dataset adapters yield compacted chunks: indptr (cells+1), challenge-axis columns,
# counts and per-cell target labels.

def h5ad_genes(f, spec):
    if spec.get('index_genes'):
        return f['var'][f['var'].attrs['_index']].asstr()[:]
    return column(f['var'], spec['gene'])


def h5ad_labels(path, spec):
    with h5py.File(path, 'r') as f:
        return np.array([normalize_label(t) for t in column(f['obs'], spec['target'])], dtype=object)


def h5ad_chunks(path, spec, genes, chunk=20000):
    labels = h5ad_labels(path, spec)
    with h5py.File(path, 'r') as f:
        cmap = column_map(h5ad_genes(f, spec), genes)
        x = f['X']
        n = len(labels)
        for start in range(0, n, chunk):
            stop = min(start + chunk, n)
            if isinstance(x, h5py.Dataset):
                block = x[start:stop]
                rows, cols = np.nonzero(block)
                data = block[rows, cols]
                del block
                indptr = np.concatenate([[0], np.cumsum(np.bincount(rows, minlength=stop - start))])
                indices = cmap[cols]
                del rows, cols
            else:
                p0, p1 = int(x['indptr'][start]), int(x['indptr'][stop])
                indptr = x['indptr'][start:stop + 1].astype(np.int64) - p0
                indices = cmap[x['indices'][p0:p1]]
                data = x['data'][p0:p1]
            yield (*compact(indptr, indices, data), labels[start:stop])


def orion_lookup(genes):
    meta = pd.read_parquet(DATA / 'raw/xatlas_orion/metadata/gene_metadata.parquet')
    index = {g: i for i, g in enumerate(genes)}
    lookup = np.full(int(meta.gene_token_id.max()) + 1, -1, dtype=np.int64)
    lookup[meta.gene_token_id.to_numpy()] = [index.get(str(g), -1) for g in meta.gene_name]
    return lookup


def orion_files(line):
    return sorted((DATA / 'raw/xatlas_orion/data').glob(f'{line}_Batch*.parquet'), key=lambda p: int(p.stem.split('Batch')[1]))


def _orion_batch(args):
    path, lookup = args
    table = pq.read_table(path, columns=['gene_token_id', 'gene_expression', 'gene_target'])
    labels = np.array([normalize_label(t) for t in table.column('gene_target').to_pylist()], dtype=object)
    tokens = table.column('gene_token_id').combine_chunks()
    values = table.column('gene_expression').combine_chunks()
    offsets = tokens.offsets.to_numpy().astype(np.int64)
    if not np.array_equal(offsets, values.offsets.to_numpy()):
        raise ValueError(f'{path}: token and expression lists disagree')
    start, stop = offsets[0], offsets[-1]
    indices = lookup[tokens.values.to_numpy()[start:stop]]
    result = compact(offsets - start, indices, values.values.to_numpy()[start:stop])
    del table, tokens, values, indices
    return (*result, labels)


def orion_chunks(line, genes, workers=4):
    lookup = orion_lookup(genes)
    with ProcessPoolExecutor(workers) as pool:
        pending = []
        for f in orion_files(line):
            pending.append(pool.submit(_orion_batch, (f, lookup)))
            if len(pending) >= workers:
                yield pending.pop(0).result()
        for future in pending:
            yield future.result()


DATASETS = {
    'replogle_k562_gwps': dict(kind='h5ad', path='raw/replogle/ReplogleWeissman2022_K562_gwps.h5ad', target='gene', gene='gene_name'),
    'replogle_k562_essential': dict(kind='h5ad', path='raw/replogle/ReplogleWeissman2022_K562_essential.h5ad', target='gene', gene='gene_name'),
    'replogle_rpe1': dict(kind='h5ad', path='raw/replogle/ReplogleWeissman2022_rpe1.h5ad', target='gene', gene='gene_name'),
    'nadig_hepg2': dict(kind='h5ad', path='raw/nadig/GSE264667_hepg2_raw_singlecell_01.h5ad', target='gene', gene='gene_name'),
    'nadig_jurkat': dict(kind='h5ad', path='raw/nadig/GSE264667_jurkat_raw_singlecell_01.h5ad', target='gene', gene='gene_name'),
    'vcc2025_h1': dict(kind='h5ad', path='raw/vcc2025/adata_Training.h5ad', target='target_gene', index_genes=True),
    # Feng 2026 non-fitness screen (iPSC, 34 donors). Controls are the authors' UNASSIGNED cells, not non-targeting
    # guides (scripts/data/import_feng_counts.py maps them to 'non-targeting'); use as a source, centred, not as truth.
    'feng_nonfitness': dict(kind='h5ad', path='campaign/20260910/feng/nonfitness.h5ad', target='target_gene',
                            index_genes=True),
    'orion_hct116': dict(kind='orion', line='HCT116'),
    'orion_hek293t': dict(kind='orion', line='HEK293T'),
}


class Accumulator:
    """Sums counts per (half, label, gene) on the GPU and samples control cells."""

    def __init__(self, n_genes, name, labels, expected_controls):
        self.n_genes = n_genes
        self.targets = sorted(set(labels) - {UNASSIGNED})
        self.index = {t: i for i, t in enumerate(self.targets)}
        self.k = len(self.targets)
        self.sums = torch.zeros((2, self.k, n_genes), dtype=torch.float64, device='cuda')
        self.cells = np.zeros((2, self.k), np.int64)
        self.umis = np.zeros((2, self.k), np.float64)
        self.rng = np.random.default_rng(stable_seed(SEED, name))
        self.keep_probability = min(1.0, RESERVOIR / max(int(expected_controls), 1))
        self.reservoir = []

    def add(self, indptr, indices, data, labels):
        n = len(labels)
        halves = (self.rng.random(n) < 0.5).astype(np.int64)
        rows = np.fromiter((self.index.get(t, -1) for t in labels), dtype=np.int64, count=n)
        if np.any((labels != UNASSIGNED) & (rows < 0)):
            raise ValueError(f'Unexpected labels: {sorted(set(labels[(labels != UNASSIGNED) & (rows < 0)]))[:5]}')
        key = np.where(rows >= 0, halves * self.k + rows, -1)
        per_cell = torch.from_numpy(np.diff(indptr)).cuda()
        key_nnz = torch.repeat_interleave(torch.from_numpy(key).cuda(), per_cell)
        columns = torch.from_numpy(indices).cuda().long()
        counts = torch.from_numpy(data).cuda().double()
        valid = key_nnz >= 0
        self.sums.view(-1).index_add_(0, key_nnz[valid] * self.n_genes + columns[valid], counts[valid])
        cell = torch.repeat_interleave(torch.arange(n, device='cuda'), per_cell)
        totals = torch.zeros(n, dtype=torch.float64, device='cuda').index_add_(0, cell, counts).cpu().numpy()
        del per_cell, key_nnz, columns, counts, valid, cell
        keep = rows >= 0
        np.add.at(self.cells, (halves[keep], rows[keep]), 1)
        np.add.at(self.umis, (halves[keep], rows[keep]), totals[keep])
        controls = np.flatnonzero(labels == CONTROL)
        for c in controls[self.rng.random(len(controls)) < self.keep_probability]:
            s, e = indptr[c], indptr[c + 1]
            self.reservoir.append((indices[s:e].copy(), data[s:e].copy()))

    def reservoir_matrix(self):
        indptr = np.concatenate([[0], np.cumsum([len(c[0]) for c in self.reservoir])]).astype(np.int64)
        indices = np.concatenate([c[0] for c in self.reservoir]) if self.reservoir else np.array([], np.int32)
        data = np.concatenate([c[1] for c in self.reservoir]) if self.reservoir else np.array([], np.float32)
        x = sp.csr_matrix((data, indices, indptr), shape=(len(self.reservoir), self.n_genes))
        x.sum_duplicates()
        return x


def build(name, limit=None):
    spec, genes = DATASETS[name], axis()
    root = OUT / name
    mask = np.zeros(len(genes), bool)
    if spec['kind'] == 'orion':
        files = orion_files(spec['line'])
        sources = [file_identity(f) for f in files]
        lookup = orion_lookup(genes)
        mask[lookup[lookup >= 0]] = True
        census = pd.read_parquet(DATA / 'campaign/20260911/design_audit/orion_census.parquet', columns=['gene_target', 'line', 'cells'])
        census = census[census.line == spec['line']]
        normalized = census.gene_target.map(normalize_label)
        labels = np.array(sorted(normalized.unique()), dtype=object)
        expected_controls = int(census.loc[normalized == CONTROL, 'cells'].sum())
        chunks = orion_chunks(spec['line'], genes)
    else:
        path = DATA / spec['path']
        sources = [file_identity(path)]
        with h5py.File(path, 'r') as f:
            cmap = column_map(h5ad_genes(f, spec), genes)
        mask[cmap[cmap >= 0]] = True
        labels = h5ad_labels(path, spec)
        expected_controls = int((labels == CONTROL).sum())
        chunks = h5ad_chunks(path, spec, genes)
    identity = {'dataset': name, 'sources': sources, 'axis': file_identity(DATA / 'challenge2026/gene_names.csv'),
                'code': file_identity(__file__), 'seed': SEED, 'reservoir': RESERVOIR, 'limit': limit}
    marker = root / 'complete.json'
    if cache_valid(marker, identity):
        print(f'[atlas] {name} present', flush=True)
        return root
    root.mkdir(parents=True, exist_ok=True)
    acc, started, n_cells = Accumulator(len(genes), name, labels, expected_controls), time.time(), 0
    for i, (indptr, indices, data, chunk_labels) in enumerate(chunks):
        acc.add(indptr, indices, data, chunk_labels)
        n_cells += len(chunk_labels)
        if (i + 1) % 10 == 0:
            print(f'[atlas] {name}: {i + 1} chunks, {n_cells} cells, {time.time() - started:.0f}s', flush=True)
        if limit and i + 1 >= limit:
            break
    np.save(root / 'sums.npy', acc.sums.to(torch.float32).cpu().numpy())
    sp.save_npz(root / 'controls.npz', acc.reservoir_matrix())
    np.save(root / 'measured.npy', mask)
    pd.DataFrame({'target': acc.targets, 'cells_a': acc.cells[0], 'cells_b': acc.cells[1],
                  'umi_a': acc.umis[0], 'umi_b': acc.umis[1]}).to_csv(root / 'targets.csv', index=False)
    outputs = [root / 'sums.npy', root / 'controls.npz', root / 'measured.npy', root / 'targets.csv']
    complete(marker, identity, outputs, cells=n_cells, labels=acc.k, measured_genes=int(mask.sum()),
             control_cells_kept=len(acc.reservoir), seconds=round(time.time() - started, 1))
    print(f'[atlas] {name}: done, {n_cells} cells, {acc.k} labels, {int(mask.sum())} measured genes, '
          f'{len(acc.reservoir)} reservoir controls, {time.time() - started:.0f}s', flush=True)
    del acc
    torch.cuda.empty_cache()
    return root


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('datasets', nargs='+', choices=sorted(DATASETS))
    p.add_argument('--limit', type=int, default=None, help='process only this many chunks (smoke test)')
    p.add_argument('--out', type=Path, default=OUT)
    a = p.parse_args()
    OUT = a.out
    for d in a.datasets:
        build(d, a.limit)
