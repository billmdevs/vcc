"""O6 (pre-registered JOURNAL 2026-11-02 06:47Z): cis-neighbour magnitudes in a DE head.

On tested genes (control CPM > 5) within 2 kb of the row target's TSS (own gene excluded): lfc = min(current, profile),
call_lfc = min(current, -10) (so the gene is called), call priority = the row's maximum + 1 (so it leads the order).
Profiles: 'h1' = H1 Flex (-2.556 / -0.916 / -0.415 at <= 0.5 / 1 / 2 kb); 'weak' = O6c (-1.0 / -0.6 / -0.3).
    o6_cis_head.py <head.npz> <controls.h5ad> <out.npz> --profile h1|weak
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ANN = DATA_ROOT / 'raw/annotation/ensembl110_genes.tsv'
PROFILES = {'h1': [(0.5, -2.556393), (1.0, -0.916291), (2.0, -0.415037)],
            'weak': [(0.5, -1.0), (1.0, -0.6), (2.0, -0.3)]}


def cis_targets(targets, genes, cpm, profile, max_kb=2.0):
    ann = pd.read_csv(ANN, sep='\t').drop_duplicates('gene_name').set_index('gene_name')
    chrom = ann.chrom.astype(str).reindex(genes).to_numpy()
    tss = ann.tss.reindex(genes).to_numpy(dtype=np.float64)
    mask = np.zeros((len(targets), len(genes)), dtype=bool)
    val = np.zeros((len(targets), len(genes)))
    for r, t in enumerate(targets):
        if t not in ann.index:
            continue
        d = np.abs(tss - float(ann.at[t, 'tss']))
        near = np.flatnonzero((chrom == str(ann.at[t, 'chrom'])) & np.isfinite(d) & (d <= max_kb * 1000)
                              & (genes != t) & (cpm > 5.0))
        lo = 0.0
        for edge, v in profile:
            m = (d[near] > lo * 1000 - 1e-9) & (d[near] <= edge * 1000)
            mask[r, near[m]] = True
            val[r, near[m]] = v
            lo = edge
    return mask, val


def apply(head, mask, val, prio_key='priority'):
    out = dict(head)
    lfc = head['lfc'].astype(np.float64).copy()
    call = head['call_lfc'].astype(np.float64).copy()
    pr = head[prio_key].astype(np.float64).copy()
    lfc[mask] = np.minimum(lfc[mask], val[mask])
    call[mask] = np.minimum(call[mask], -10.0)
    top = pr.max(axis=1, keepdims=True) + 1.0
    pr = np.where(mask, np.broadcast_to(top, pr.shape), pr)
    out['lfc'] = lfc.astype(head['lfc'].dtype)
    out['call_lfc'] = call.astype(head['call_lfc'].dtype)
    out[prio_key] = pr.astype(head[prio_key].dtype)
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('head', type=Path)
    p.add_argument('controls', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--profile', choices=list(PROFILES), required=True)
    a = p.parse_args()
    head = dict(np.load(a.head))
    targets, genes = head['targets'].astype(str), head['genes'].astype(str)
    vis = ad.read_h5ad(a.controls)
    assert list(vis.var_names.astype(str)) == list(genes)
    X = sp.csr_matrix(vis.X)
    lib = np.maximum(np.asarray(X.sum(axis=1)).ravel(), 1)
    cpm = np.asarray(X.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
    mask, val = cis_targets(targets, genes, cpm, PROFILES[a.profile])
    before = head['lfc'][mask]
    out = apply(head, mask, val)
    np.savez_compressed(a.out, **out)
    print(json.dumps({'profile': a.profile, 'entries': int(mask.sum()), 'rows': int(mask.any(axis=1).sum()),
                      'lfc_before_median': float(np.median(before)) if before.size else None,
                      'lfc_after_median': float(np.median(out['lfc'][mask])) if before.size else None,
                      'entries_changed_lfc': int((out['lfc'][mask] != before).sum())}))


if __name__ == '__main__':
    main()
