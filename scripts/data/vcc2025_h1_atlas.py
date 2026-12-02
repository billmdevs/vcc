"""VCC 2025 H1 (Arc, 10x Flex) training + validation + test -> atlas source `vcc2025_h1_full` (all 300 public targets).

The three public splits share Arc's Flex runs (batch labels Flex_*), so their non-targeting cells are pooled into one control
row. Genes are matched to the challenge axis by symbol. Each target's cells are split into two halves by a stable hash of the
cell barcode. Output matches the other atlas sources: sums.npy (2, n_targets, G), targets.csv, measured.npy, controls.npz
(up to 20,000 control cells), build.json. Read in row blocks from backed h5ads, so memory stays bounded.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import hashlib
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26.challenge import axis
from vcc26.provenance import complete, file_identity

DATA = DATA_ROOT
SPLITS = [DATA / 'raw/vcc2025' / f for f in ('adata_Training.h5ad', 'adata_Validation.h5ad', 'adata_Test.h5ad')]


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, default=DATA / 'atlas/vcc2025_h1_full')
    p.add_argument('--block', type=int, default=20000)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    genes = axis()
    gi = {g: i for i, g in enumerate(genes)}
    index, sums, tab, controls, batches = {}, [], [], [], {}
    measured = np.zeros(len(genes), bool)
    n_cells = 0
    for path in SPLITS:
        adata = ad.read_h5ad(path, backed='r')
        col = np.array([gi.get(s, -1) for s in adata.var_names.astype(str)])
        keep = col >= 0
        measured[col[keep]] = True
        M = sp.csr_matrix((np.ones(int(keep.sum()), np.float32), (np.flatnonzero(keep), col[keep])),
                          shape=(adata.shape[1], len(genes)))
        targets = adata.obs['target_gene'].astype(str).to_numpy()
        barcodes = adata.obs_names.astype(str).to_numpy()
        for b in adata.obs['batch'].astype(str).unique():
            batches.setdefault(b, []).append(path.name)
        half = np.array([int(hashlib.sha256(x.encode()).hexdigest()[:8], 16) % 2 for x in barcodes])
        for start in range(0, adata.shape[0], a.block):
            stop = min(start + a.block, adata.shape[0])
            E = sp.csr_matrix(sp.csr_matrix(adata.X[start:stop], dtype=np.float32) @ M)
            t, h = targets[start:stop], half[start:stop]
            for name in np.unique(t):
                if name not in index:
                    index[name] = len(index)
                    sums.append(np.zeros((2, len(genes))))
                    tab.append([0, 0, 0.0, 0.0])
                i = index[name]
                for side in (0, 1):
                    rows = np.flatnonzero((t == name) & (h == side))
                    if len(rows):
                        s = np.asarray(E[rows].sum(axis=0)).ravel()
                        sums[i][side] += s
                        tab[i][side] += len(rows)
                        tab[i][2 + side] += float(s.sum())
            ctrl = np.flatnonzero(t == 'non-targeting')
            if len(ctrl):
                controls.append(E[ctrl])
            n_cells += stop - start
            print(f'{path.name}: {stop}/{adata.shape[0]} cells, targets so far {len(index)}', flush=True)
        adata.file.close()
    names = sorted(x for x in index if x != 'non-targeting') + ['non-targeting']
    S = np.zeros((2, len(names), len(genes)), np.float32)
    table = []
    for j, name in enumerate(names):
        i = index[name]
        S[:, j] = sums[i]
        ca, cb, ua, ub = tab[i]
        table.append(dict(target=name, cells_a=int(ca), cells_b=int(cb), umi_a=ua, umi_b=ub))
    np.save(a.out / 'sums.npy', S)
    pd.DataFrame(table).to_csv(a.out / 'targets.csv', index=False)
    np.save(a.out / 'measured.npy', measured)
    C = sp.vstack(controls).tocsr()
    rng = np.random.default_rng(20261007)
    C = C[np.sort(rng.choice(C.shape[0], min(20000, C.shape[0]), replace=False))]
    sp.save_npz(a.out / 'controls.npz', C)
    record = {'dataset': 'vcc2025_h1_full', 'sources': [file_identity(p) for p in SPLITS], 'cells': n_cells,
              'targets': len(names) - 1, 'control_cells': int(sum(c.shape[0] for c in controls)),
              'measured_genes': int(measured.sum()), 'batches': {b: sorted(set(v)) for b, v in batches.items()},
              'halves': 'sha256(barcode) parity', 'code': file_identity(Path(__file__).resolve())}
    (a.out / 'build.json').write_text(json.dumps(record, indent=1))
    complete(a.out / 'complete.json', record, [a.out / 'sums.npy', a.out / 'targets.csv', a.out / 'measured.npy',
                                               a.out / 'controls.npz'])
    print(json.dumps({k: v for k, v in record.items() if k != 'batches'}), flush=True)
    shared = [b for b, v in batches.items() if len(set(v)) > 1]
    print(f'batches shared across splits: {len(shared)} of {len(batches)}', flush=True)


if __name__ == '__main__':
    main()
