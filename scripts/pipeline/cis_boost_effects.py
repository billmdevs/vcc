"""Pooled-moment effects with the CRISPRi neighbourhood up-weighted, for a pds test.

Genes whose TSS lies within `--window` bp of the target's TSS are knocked down by CRISPRi
itself, measured to transfer across cell lines at cosine ~0.9 while holding <1% of the
effect energy. pds ranks a target's predicted profile against every real profile, so a
component that is both reliable and unique to the target should sharpen retrieval. Only
predicted DECREASES in that window are multiplied by `--boost`; everything else, including
the per-cell head, is the incumbent's.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse

import numpy as np
import pandas as pd

ANN = DATA_ROOT / 'raw/annotation/ensembl110_genes.tsv'


def neighbours(targets, genes, window):
    ann = pd.read_csv(ANN, sep='\t').drop_duplicates('gene_name').set_index('gene_name')
    chrom = ann.chrom.astype(str).reindex(genes).to_numpy()
    tss = ann.tss.reindex(genes).to_numpy(dtype=np.float64)
    mask = np.zeros((len(targets), len(genes)), dtype=bool)
    for r, t in enumerate(targets):
        if t not in ann.index:
            continue
        d = np.abs(tss - float(ann.at[t, 'tss']))
        mask[r] = (chrom == str(ann.at[t, 'chrom'])) & np.isfinite(d) & (d <= window) & (genes != t)
    return mask


def main():
    p = argparse.ArgumentParser()
    p.add_argument('effects', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--boost', type=float, default=3.0)
    p.add_argument('--window', type=float, default=10_000)
    a = p.parse_args()
    with np.load(a.effects) as f:
        targets, genes, lfc = f['targets'].astype(str), f['genes'].astype(str), f['lfc'].astype(np.float64)
        extra = {k: f[k] for k in f.files if k not in ('targets', 'genes', 'lfc', 'bulk_lfc')}
        base = f['bulk_lfc'].astype(np.float64) if 'bulk_lfc' in f.files else lfc
    cis = neighbours(targets, genes, a.window)
    bulk = base.copy()
    sel = cis & (bulk < 0)
    bulk[sel] *= a.boost
    np.savez_compressed(a.out, targets=targets, genes=genes, lfc=lfc, bulk_lfc=bulk, **extra)
    print(f'{a.out.name}: {int(cis.sum())} neighbour entries over {int(cis.any(axis=1).sum())} targets, '
          f'{int(sel.sum())} predicted decreases boosted x{a.boost}', flush=True)


if __name__ == '__main__':
    main()
