"""Apply a distance-based CRISPRi neighbour knockdown floor to pooled-moment effects (log2 vs control).

CRISPRi represses genes whose TSS lies near the target's: public screens measure about -0.8 to -1.1
log2 within 1 kb (K562, HCT116; -0.5 in HEK293T), -0.23 to -0.76 at 1-2 kb, -0.1 to -0.35 at 5-10 kb
(journal 09-11). The transferred pooled effects under-call these: on E's A/B/C effects half of the
expressed <1 kb neighbours sit above -0.5. Here each expressed neighbour (control > --min-cpm) gets
min(current, floor(d)), floor = --f1 (<1 kb), --f2 (1-2 kb), --f5 (2-5 kb), --f10 (5-10 kb). The
neighbour floor is context-independent and does not read any evaluation data.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from cell_eval2.metrics.delta import _across_pert_budget, _row_weights
from vcc26 import challenge

ANN = DATA_ROOT / 'raw/annotation/ensembl110_genes.tsv'
TS = 5e4


def main():
    p = argparse.ArgumentParser()
    p.add_argument('in_dir', type=Path)
    p.add_argument('out_dir', type=Path)
    p.add_argument('--f1', type=float, default=-1.0)
    p.add_argument('--f2', type=float, default=-0.5)
    p.add_argument('--f5', type=float, default=-0.25)
    p.add_argument('--f10', type=float, default=-0.1)
    p.add_argument('--min-cpm', type=float, default=5.0)
    a = p.parse_args()
    ann = pd.read_csv(ANN, sep='\t').drop_duplicates('gene_name').set_index('gene_name')
    a.out_dir.mkdir(parents=True, exist_ok=True)
    meta = {'floors': {'<1kb': a.f1, '1-2kb': a.f2, '2-5kb': a.f5, '5-10kb': a.f10}, 'min_cpm': a.min_cpm, 'contexts': {}}
    for ctx in challenge.contexts():
        f = np.load(a.in_dir / f'{ctx}.npz')
        targets, genes, bl = f['targets'].astype(str), f['genes'].astype(str), f['lfc'].astype(np.float64)
        counts = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X, dtype=np.float64)
        share = np.asarray(counts.sum(axis=0)).ravel()
        share /= share.sum()
        cpm = share * 1e6
        chrom = ann.chrom.astype(str).reindex(genes).to_numpy()
        tss = ann.tss.reindex(genes).to_numpy(dtype=np.float64)
        out = bl.copy()
        changed = 0
        for r, t in enumerate(targets):
            if t not in ann.index:
                continue
            d = np.abs(tss - float(ann.at[t, 'tss']))
            near = (chrom == str(ann.at[t, 'chrom'])) & np.isfinite(d) & (d <= 10_000) & (genes != t) & (cpm > a.min_cpm)
            idx = np.flatnonzero(near)
            floor = np.where(d[idx] < 1000, a.f1, np.where(d[idx] < 2000, a.f2, np.where(d[idx] < 5000, a.f5, a.f10)))
            low = out[r, idx] > floor
            changed += int(low.sum())
            out[r, idx[low]] = floor[low]
        gi = {g: i for i, g in enumerate(genes)}
        cols = {k: gi[t] for k, t in enumerate(targets) if t in gi}
        w = _row_weights(len(targets), len(genes), cols)

        def budget(x):
            q = share[None, :] * np.exp2(x)
            q /= q.sum(axis=1, keepdims=True)
            return _across_pert_budget(np.log1p(TS * q), cols, w)
        b0, b1 = budget(bl), budget(out)
        np.savez_compressed(a.out_dir / f'{ctx}.npz', targets=targets, genes=genes, lfc=out)
        meta['contexts'][ctx] = {'entries_floored': changed, 'budget_before': b0, 'budget_after': b1, 'budget_ratio': b1 / b0}
        print(ctx, json.dumps(meta['contexts'][ctx]), flush=True)
    (a.out_dir / 'config.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
