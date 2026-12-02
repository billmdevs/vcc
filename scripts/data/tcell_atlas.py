"""Atlas screens from the CD4+ T cell pseudobulk counts (Zhu, Dann et al., Cell 2026).

GWCD4i.pseudobulk_merged.h5ad holds summed UMI counts per guide x donor x culture
condition, measured with 10x Flex (the challenge chemistry). Each condition becomes one
screen in the format written by scripts/data/pseudobulk_atlas.py. The two halves are disjoint
donor pairs rather than random cell halves, so their difference also carries donor
variation: a conservative noise estimate. Targeting guides can be restricted to those
the authors flagged as effective. Sums are accumulated on the CPU from contiguous CSR
slices, so this can run while the GPU is busy.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import time

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26.provenance import cache_valid, complete, file_identity

DATA = DATA_ROOT
SOURCE = DATA / 'raw/tcell_marson2025/GWCD4i.pseudobulk_merged.h5ad'
OUT = DATA / 'atlas'
CONTROL = 'non-targeting'


def axis():
    return pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()


def column(group, name):
    v = group[name]
    if isinstance(v, h5py.Group):
        if 'categories' in v:
            return np.asarray(pd.Categorical.from_codes(v['codes'][:], v['categories'].asstr()[:]).astype(str), dtype=object)
        if 'values' in v:
            return v['values'].asstr()[:] if v['values'].dtype.kind in 'OS' else v['values'][:]
        raise ValueError(f'Unsupported encoding for {name}')
    return v.asstr()[:] if v.dtype.kind in 'OS' else v[:]


def is_control(guide_type):
    text = str(guide_type).lower().replace('_', '-')
    return 'non-targeting' in text or text in {'ntc', 'nontargeting', 'negative-control'}


def accumulate(x, rows, keys, cmap, n_keys, n_genes, chunk=4000, name=''):
    """Sum CSR rows into dense (n_keys x n_genes) on the challenge axis."""
    pointer = x['indptr'][:]
    sums = np.zeros((n_keys, n_genes), dtype=np.float64)
    started = time.time()
    for i, start in enumerate(range(0, len(rows), chunk)):
        block = rows[start:start + chunk]
        segments = np.split(block, np.flatnonzero(np.diff(block) != 1) + 1)
        data, indices, lengths = [], [], []
        for seg in segments:
            s, e = int(pointer[seg[0]]), int(pointer[seg[-1] + 1])
            data.append(x['data'][s:e])
            indices.append(x['indices'][s:e])
            lengths.append(np.diff(pointer[seg[0]:seg[-1] + 2]))
        columns = cmap[np.concatenate(indices)]
        owners = np.repeat(keys[block], np.concatenate(lengths))
        keep = columns >= 0
        matrix = sp.csr_matrix((np.concatenate(data)[keep], (owners[keep], columns[keep])), shape=(n_keys, n_genes))
        touched = np.unique(keys[block])
        sums[touched] += matrix[touched].toarray()
        if (i + 1) % 5 == 0:
            print(f'[tcell] {name}: {start + len(block)}/{len(rows)} pseudobulks, {time.time() - started:.0f}s', flush=True)
    return sums


def build(condition, effective_only=True):
    genes = axis()
    name = f'tcell_{condition.lower()}' + ('' if effective_only else '_allguides')
    root = OUT / name
    identity = {'dataset': name, 'source': file_identity(SOURCE), 'axis': file_identity(DATA / 'challenge2026/gene_names.csv'),
                'code': file_identity(__file__), 'condition': condition, 'effective_only': effective_only,
                'halves': 'sorted donor ids, first two vs last two'}
    marker = root / 'complete.json'
    if cache_valid(marker, identity):
        print(f'[tcell] {name} present', flush=True)
        return root
    started = time.time()
    with h5py.File(SOURCE, 'r') as f:
        obs = f['obs']
        frame = pd.DataFrame({c: column(obs, c) for c in ['donor_id', 'culture_condition', 'perturbed_gene_name', 'guide_type', 'n_cells', 'total_counts']})
        frame['effective'] = column(obs, 'keep_effective_guides').astype(bool)
        index = {g: i for i, g in enumerate(genes)}
        cmap = np.array([index.get(str(g), -1) for g in column(f['var'], 'gene_name')], dtype=np.int64)
        measured = np.zeros(len(genes), bool)
        measured[cmap[cmap >= 0]] = True
        control = frame.guide_type.map(is_control).to_numpy()
        frame['label'] = np.where(control, CONTROL, frame.perturbed_gene_name.astype(str))
        use = (frame.culture_condition == condition).to_numpy() & (control | frame.effective.to_numpy() | (not effective_only))
        donors = sorted(frame.loc[use, 'donor_id'].unique())
        if len(donors) != 4:
            raise ValueError(f'Expected four donors, found {donors}')
        frame['half'] = frame.donor_id.map({d: int(i >= 2) for i, d in enumerate(donors)})
        rows = np.flatnonzero(use)
        labels = sorted(frame.loc[use, 'label'].unique())
        lookup = {t: i for i, t in enumerate(labels)}
        keys = frame.half.to_numpy() * len(labels) + np.array([lookup.get(t, 0) for t in frame.label.to_numpy()])
        x = f['X']
        if isinstance(x, h5py.Dataset):
            raise ValueError('Expected a sparse pseudobulk matrix')
        sums = accumulate(x, rows, keys.astype(np.int64), cmap, 2 * len(labels), len(genes), name=name)
        selected = frame.iloc[rows]
    root.mkdir(parents=True, exist_ok=True)
    np.save(root / 'sums.npy', sums.reshape(2, len(labels), len(genes)).astype(np.float32))
    np.save(root / 'measured.npy', measured)
    sp.save_npz(root / 'controls.npz', sp.csr_matrix((0, len(genes)), dtype=np.float32))
    table = selected.groupby(['label', 'half']).agg(cells=('n_cells', 'sum'), umi=('total_counts', 'sum')).unstack('half').fillna(0).reindex(labels)
    pd.DataFrame({'target': labels, 'cells_a': table[('cells', 0)].to_numpy(), 'cells_b': table[('cells', 1)].to_numpy(),
                  'umi_a': table[('umi', 0)].to_numpy(), 'umi_b': table[('umi', 1)].to_numpy()}).to_csv(root / 'targets.csv', index=False)
    outputs = [root / 'sums.npy', root / 'measured.npy', root / 'controls.npz', root / 'targets.csv']
    complete(marker, identity, outputs, labels=len(labels), pseudobulks=int(len(rows)), donors=donors,
             measured_genes=int(measured.sum()), seconds=round(time.time() - started, 1))
    print(f'[tcell] {name}: {len(labels)} labels from {len(rows)} pseudobulks, {int(measured.sum())} measured genes, '
          f'{time.time() - started:.0f}s', flush=True)
    return root


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('conditions', nargs='*', default=['Rest', 'Stim8hr', 'Stim48hr'])
    p.add_argument('--all-guides', action='store_true')
    a = p.parse_args()
    for c in a.conditions:
        build(c, effective_only=not a.all_guides)
