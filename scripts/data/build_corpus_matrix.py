"""Densify a signature corpus to (targets x challenge gene axis) for pooling.

`TransferLibrary` deliberately filters to the panel being predicted, which is right for
per-target transfer and wrong for pooling: borrowing strength across functionally similar
genes needs every target the source measured, not just the 300 we are asked about.

Stored as a float32 .npy plus its target list, so the cost is paid once per corpus.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse, json

import numpy as np
import polars as pl

from vcc26 import challenge
from vcc26.provenance import atomic_json, file_identity

SIG = DATA_ROOT / 'signatures'
OUT = DATA_ROOT / 'cache/corpus_matrix'


def build(corpus, chunk=25):
    OUT.mkdir(parents=True, exist_ok=True)
    dest, meta = OUT / f'{corpus}.npy', OUT / f'{corpus}.json'
    genes = challenge.axis().astype(str)
    gindex = {g: i for i, g in enumerate(genes)}
    path = SIG / f'{corpus}.de.parquet'
    identity = {'source': file_identity(path), 'axis_genes': len(genes), 'code': file_identity(__file__)}
    if meta.exists() and json.loads(meta.read_text()).get('identity') == identity and dest.exists():
        stored = json.loads(meta.read_text())
        return np.load(dest, mmap_mode='r'), np.array(stored['targets'], dtype=object)
    targets = (pl.scan_parquet(path).select('target').unique().collect()
               .get_column('target').sort().to_list())
    tindex = {t: i for i, t in enumerate(targets)}
    M = np.zeros((len(targets), len(genes)), dtype=np.float32)
    # Stream by target blocks: the full frame is 80-220M rows and materializing the
    # index columns for all of them at once costs more memory than the output matrix.
    for start in range(0, len(targets), max(1, len(targets) // chunk)):
        block = targets[start:start + max(1, len(targets) // chunk)]
        if not block:
            continue
        f = (pl.scan_parquet(path).filter(pl.col('target').is_in(block))
             .select(['target', 'gene', 'log2_fold_change'])
             .filter(pl.col('log2_fold_change').is_finite()).collect())
        ti = np.array([tindex[t] for t in f.get_column('target').to_list()], dtype=np.int64)
        gj = np.array([gindex.get(g, -1) for g in f.get_column('gene').to_list()], dtype=np.int64)
        v = f.get_column('log2_fold_change').to_numpy().astype(np.float32)
        ok = gj >= 0
        M[ti[ok], gj[ok]] = v[ok]
        print(f'  {corpus}: {start + len(block)}/{len(targets)} targets', flush=True)
    np.save(dest, M)
    atomic_json(meta, {'identity': identity, 'targets': list(targets)})
    return np.load(dest, mmap_mode='r'), np.array(targets, dtype=object)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('corpora', nargs='+')
    a = p.parse_args()
    for c in a.corpora:
        M, t = build(c)
        nz = int((np.asarray(M[:50]) != 0).sum())
        print(f'{c}: {M.shape} targets={len(t)} nonzero-in-first-50-rows={nz}', flush=True)
