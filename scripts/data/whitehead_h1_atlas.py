"""Saunders et al. 2026 (Whitehead) H1 hESC CRISPRi Perturb-seq, GSE295214 -> atlas source `whitehead_h1`.

Input: GSE295214_RAW.tar (85 Cell Ranger filtered_feature_bc_matrix.h5, 10x 5' with CRISPR guide capture; guide names
GENE_strand_pos.23-P1P2, controls `non-targeting_NNNNN`). A cell is assigned to a guide when that guide holds >= 5 UMIs and
>= 80% of the cell's guide UMIs. Gene expression features are matched to the challenge gene axis by symbol (duplicates
summed). Each target's cells are split into two halves by a stable hash of sample + barcode. Output matches the other atlas
sources: sums.npy (2, n_targets, G), targets.csv, measured.npy, controls.npz (up to 20,000 control cells), build.json.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import hashlib
import json
import tarfile

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26.challenge import axis
from vcc26.provenance import complete, file_identity

DATA = DATA_ROOT
SRC = DATA / 'raw/h1_saunders2026/GSE295214_RAW.tar'


def read_h5(fileobj):
    with h5py.File(fileobj, 'r') as f:
        m = f['matrix']
        X = sp.csc_matrix((m['data'][:], m['indices'][:], m['indptr'][:]), shape=tuple(m['shape'][:])).T.tocsr()
        ft = m['features/feature_type'][:].astype(str)
        names = m['features/name'][:].astype(str)
        barcodes = m['barcodes'][:].astype(str)
    return X, ft, names, barcodes


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, default=DATA / 'atlas/whitehead_h1')
    p.add_argument('--min-umi', type=int, default=5)
    p.add_argument('--min-frac', type=float, default=0.8)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    genes = axis()
    gi = {g: i for i, g in enumerate(genes)}
    target_index, sums, counts_tab, controls = {}, [], [], []
    measured = np.zeros(len(genes), bool)
    n_cells = n_assigned = 0
    with tarfile.open(SRC) as tar:
        members = [m for m in tar.getmembers() if m.name.endswith('.h5')]
        for k, mem in enumerate(members):
            X, ft, names, barcodes = read_h5(tar.extractfile(mem))
            sample = mem.name.split('_')[0]
            gmask = ft == 'CRISPR Guide Capture'
            emask = ft == 'Gene Expression'
            G = X[:, gmask]
            gnames = names[gmask]
            tot = np.asarray(G.sum(axis=1)).ravel()
            arg = np.asarray(G.argmax(axis=1)).ravel()
            mx = np.asarray(G.max(axis=1).todense()).ravel()
            ok = (mx >= a.min_umi) & (mx >= a.min_frac * np.maximum(tot, 1))
            guide = np.where(ok, gnames[arg], '')
            target = np.array([('non-targeting' if g.startswith('non-targeting') else g.split('_')[0]) if g else ''
                               for g in guide])
            col = np.array([gi.get(s, -1) for s in names[emask]])
            keep = col >= 0
            M = sp.csr_matrix((np.ones(int(keep.sum()), np.float32), (np.flatnonzero(keep), col[keep])),
                              shape=(int(emask.sum()), len(genes)))
            E = sp.csr_matrix(X[:, emask].astype(np.float32) @ M)
            measured[col[keep]] = True
            half = np.array([int(hashlib.sha256((sample + b).encode()).hexdigest()[:8], 16) % 2 for b in barcodes])
            n_cells += len(barcodes)
            n_assigned += int(ok.sum())
            for t in np.unique(target[target != '']):
                if t not in target_index:
                    target_index[t] = len(target_index)
                    sums.append(np.zeros((2, len(genes)), np.float64))
                    counts_tab.append([0, 0, 0.0, 0.0])
                i = target_index[t]
                for h in (0, 1):
                    rows = np.flatnonzero((target == t) & (half == h))
                    if len(rows):
                        s = np.asarray(E[rows].sum(axis=0)).ravel()
                        sums[i][h] += s
                        counts_tab[i][h] += len(rows)
                        counts_tab[i][2 + h] += float(s.sum())
            ctrl = np.flatnonzero(target == 'non-targeting')
            if len(ctrl):
                controls.append(E[ctrl])
            print(f'[{k + 1}/{len(members)}] {mem.name}: cells {len(barcodes)}, assigned {ok.mean():.2f}, '
                  f'targets so far {len(target_index)}', flush=True)
    names_sorted = sorted(t for t in target_index if t != 'non-targeting') + ['non-targeting']
    S = np.zeros((2, len(names_sorted), len(genes)), np.float32)
    table = []
    for j, t in enumerate(names_sorted):
        i = target_index[t]
        S[:, j] = sums[i]
        ca, cb, ua, ub = counts_tab[i]
        table.append(dict(target=t, cells_a=int(ca), cells_b=int(cb), umi_a=ua, umi_b=ub))
    np.save(a.out / 'sums.npy', S)
    pd.DataFrame(table).to_csv(a.out / 'targets.csv', index=False)
    np.save(a.out / 'measured.npy', measured)
    C = sp.vstack(controls).tocsr()
    rng = np.random.default_rng(20261007)
    C = C[np.sort(rng.choice(C.shape[0], min(20000, C.shape[0]), replace=False))]
    sp.save_npz(a.out / 'controls.npz', C)
    record = {'dataset': 'whitehead_h1', 'source': file_identity(SRC), 'cells': n_cells, 'assigned': n_assigned,
              'targets': len(names_sorted) - 1, 'control_cells': int(sum(c.shape[0] for c in controls)),
              'measured_genes': int(measured.sum()), 'halves': 'sha256(sample + barcode) parity',
              'guide_call': {'min_umi': a.min_umi, 'min_frac': a.min_frac}, 'code': file_identity(Path(__file__).resolve())}
    (a.out / 'build.json').write_text(json.dumps(record, indent=1))
    complete(a.out / 'complete.json', record, [a.out / 'sums.npy', a.out / 'targets.csv', a.out / 'measured.npy',
                                               a.out / 'controls.npz'])
    print(json.dumps(record), flush=True)


if __name__ == '__main__':
    main()
