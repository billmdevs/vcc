"""Schnitzler et al. 2024 (Nature 626:799) TeloHAEC CRISPRi Perturb-seq -> atlas source `telohaec_schnitzler`.

Input: IGVF IGVFFI8645YMGX.h5ad (214,449 singlets x 17,472 genes; obs barcodes are GENE:GUIDE:CELL-SAMPLE, var names
SYMBOL:ENSG). Targets with alternative-TSS guides (GENE-TSS2) are merged into GENE. 'safe-targeting' and
'negative-control' cells form the non-targeting row. Each target's cells are split into two halves by a stable hash of
the cell barcode. Output matches the other atlas sources: sums.npy (2, n_targets, G) on the challenge gene axis,
targets.csv (target, cells_a, cells_b, umi_a, umi_b), measured.npy, controls.npz (up to 20,000 control cells).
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
SRC = DATA / 'raw/telohaec_schnitzler2024/IGVFFI8645YMGX.h5ad'
CONTROLS = {'safe-targeting', 'negative-control'}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, default=DATA / 'atlas/telohaec_schnitzler')
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    adata = ad.read_h5ad(SRC)
    barcodes = adata.obs['barcodes'].astype(str).to_numpy()
    target = pd.Series(barcodes).str.split(':').str[0].str.replace(r'-TSS\d+$', '', regex=True).to_numpy()
    target = np.where(np.isin(target, list(CONTROLS)), 'non-targeting', target)
    half = np.array([int(hashlib.sha256(b.encode()).hexdigest()[:8], 16) % 2 for b in barcodes])
    genes = axis()
    gi = {g: i for i, g in enumerate(genes)}
    symbols = pd.Series(adata.var_names.astype(str)).str.split(':').str[0].to_numpy()
    col = np.array([gi.get(s, -1) for s in symbols])
    keep = col >= 0
    # var -> axis map (duplicate symbols are summed)
    G = sp.csr_matrix((np.ones(int(keep.sum())), (np.flatnonzero(keep), col[keep])), shape=(len(symbols), len(genes)))
    X = sp.csr_matrix(adata.X, dtype=np.float32) @ G.astype(np.float32)
    X = sp.csr_matrix(X)
    measured = np.zeros(len(genes), bool)
    measured[col[keep]] = True
    names = np.array(sorted(set(target) - {'non-targeting'}) + ['non-targeting'])
    ti = {t: i for i, t in enumerate(names)}
    rows = np.array([ti[t] for t in target])
    sums = np.zeros((2, len(names), len(genes)), dtype=np.float32)
    table = []
    umi = np.asarray(X.sum(axis=1)).ravel()
    for h in (0, 1):
        sel = np.flatnonzero(half == h)
        M = sp.csr_matrix((np.ones(len(sel), dtype=np.float32), (rows[sel], sel)), shape=(len(names), X.shape[0]))
        sums[h] = (M @ X).toarray()
    for t, i in ti.items():
        ia, ib = (rows == i) & (half == 0), (rows == i) & (half == 1)
        table.append(dict(target=t, cells_a=int(ia.sum()), cells_b=int(ib.sum()),
                          umi_a=float(umi[ia].sum()), umi_b=float(umi[ib].sum())))
    np.save(a.out / 'sums.npy', sums)
    pd.DataFrame(table).to_csv(a.out / 'targets.csv', index=False)
    np.save(a.out / 'measured.npy', measured)
    ctrl = np.flatnonzero(target == 'non-targeting')
    rng = np.random.default_rng(20261006)
    ctrl = np.sort(rng.choice(ctrl, min(20000, len(ctrl)), replace=False))
    sp.save_npz(a.out / 'controls.npz', sp.csr_matrix(X[ctrl]))
    record = {'dataset': 'telohaec_schnitzler', 'source': file_identity(SRC), 'cells': int(X.shape[0]),
              'targets': int(len(names) - 1), 'control_cells': int((target == 'non-targeting').sum()),
              'measured_genes': int(measured.sum()), 'halves': 'sha256(barcode) parity',
              'code': file_identity(Path(__file__).resolve())}
    (a.out / 'build.json').write_text(json.dumps(record, indent=1))
    complete(a.out / 'complete.json', record, [a.out / 'sums.npy', a.out / 'targets.csv', a.out / 'measured.npy', a.out / 'controls.npz'])
    print(json.dumps(record), flush=True)


if __name__ == '__main__':
    main()
