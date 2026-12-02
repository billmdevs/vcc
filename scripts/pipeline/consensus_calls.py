"""Sign-consensus call head for the Wilcoxon members.

A public entry (biona001, results/submissions.md) ranked first the genes that at least two of
its sources called |z| > 2 in the same direction with no source contradicting, boosted their
magnitude 1.5x, and reported sign precision ~0.74 for that head against ~0.60 for broad call
sets. `reach` walks the reference's significant genes in OUR confidence order and keeps the
deepest prefix with >= 90% sign purity, so a short, high-precision head at the top of the
ordering is exactly what it rewards.

Sources: the K562 GWPS, HCT116 and HEK293T DE signatures, and the CD4 T-cell DE statistics
counted as ONE source (its three conditions share donors). The output keeps the incumbent
`lfc` (per-cell moment) and `bulk_lfc` (group sum) and adds `call_lfc`, which the emitter
uses for the call set, its signs and its graded ordering.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse

import numpy as np
import polars as pl

DATA = DATA_ROOT
SIGNATURES = ['replogle_k562_gwps', 'xatlas_hct116', 'xatlas_hek293t']
LINE = {'replogle_k562_gwps': 'K562', 'xatlas_hct116': 'HCT116', 'xatlas_hek293t': 'HEK293T'}


def strong_signs(targets, genes, exclude_line=None, z=2.0):
    """(n_sources, T, G) int8 in {-1, 0, +1}: the sign where a source is |z| > z."""
    from scipy.stats import norm
    pcut = 2 * norm.sf(z)
    ti = {t: i for i, t in enumerate(targets)}
    gi = {g: i for i, g in enumerate(genes)}
    out = []
    for name in SIGNATURES:
        if LINE[name] == exclude_line:
            continue
        df = (pl.scan_parquet(DATA / f'signatures/{name}.de.parquet')
              .filter(pl.col('target').is_in(list(targets)) & (pl.col('p_value') < pcut))
              .select(['target', 'gene', 'log2_fold_change']).collect())
        m = np.zeros((len(targets), len(genes)), dtype=np.int8)
        r = np.array([ti.get(t, -1) for t in df['target'].to_list()])
        c = np.array([gi.get(g, -1) for g in df['gene'].to_list()])
        ok = (r >= 0) & (c >= 0)
        m[r[ok], c[ok]] = np.sign(df['log2_fold_change'].to_numpy()[ok]).astype(np.int8)
        out.append(m)
    if exclude_line != 'T':
        tm = np.zeros((len(targets), len(genes)), dtype=np.int8)
        for cond in ('Rest', 'Stim8hr', 'Stim48hr'):
            with np.load(DATA / f'campaign/20260911/tcell_de/{cond}.npz') as f:
                tt, tg, lfc, padj = f['targets'].astype(str), f['genes'].astype(str), f['lfc'], f['p_adj']
            rows = np.array([ti.get(t, -1) for t in tt])
            cols = np.array([gi.get(g, -1) for g in tg])
            rsel, csel = np.flatnonzero(rows >= 0), np.flatnonzero(cols >= 0)
            sub = np.where(np.isfinite(padj[np.ix_(rsel, csel)]) & (padj[np.ix_(rsel, csel)] < 0.05),
                           np.sign(lfc[np.ix_(rsel, csel)]), 0).astype(np.int8)
            block = tm[np.ix_(rows[rsel], cols[csel])]
            # One vote per target-gene for the T-cell family: keep the first strong sign, and
            # mark a within-family disagreement as no vote.
            agree = (block == 0) | (block == sub) | (sub == 0)
            merged = np.where(block == 0, sub, np.where(agree, block, 0)).astype(np.int8)
            tm[np.ix_(rows[rsel], cols[csel])] = merged
        out.append(tm)
    return np.stack(out)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('effects', type=Path, help='npz with targets, genes, lfc (and optionally bulk_lfc)')
    p.add_argument('out', type=Path)
    p.add_argument('--boost', type=float, default=1.5)
    p.add_argument('--min-agree', type=int, default=2)
    p.add_argument('--exclude-line', default=None)
    a = p.parse_args()
    with np.load(a.effects) as f:
        targets, genes, lfc = f['targets'].astype(str), f['genes'].astype(str), f['lfc'].astype(np.float64)
        bulk = f['bulk_lfc'] if 'bulk_lfc' in f.files else None
    s = strong_signs(targets, genes, exclude_line=a.exclude_line)
    up, down = (s > 0).sum(0), (s < 0).sum(0)
    consensus = np.where((up >= a.min_agree) & (down == 0), 1, np.where((down >= a.min_agree) & (up == 0), -1, 0))
    for r, t in enumerate(targets):
        consensus[r, genes == t] = 0
    call = lfc.copy()
    head = consensus != 0
    mag = np.maximum(np.abs(call[head]), np.percentile(np.abs(lfc[lfc != 0]), 90))
    call[head] = consensus[head] * mag * a.boost
    flipped = int((np.sign(lfc[head]) == -consensus[head]).sum())
    # The scorer reads the predicted DIRECTION from the per-cell means, which the emitter sets
    # from `lfc`; a call sign alone only tilts ranks around that mean. Where the head
    # disagrees with the incumbent, the per-cell moment follows the head too.
    cell = lfc.copy()
    wrong = head & (np.sign(cell) != consensus)
    cell[wrong] = consensus[wrong] * np.maximum(np.abs(cell[wrong]), 0.1)
    extra = {'bulk_lfc': bulk} if bulk is not None else {}
    np.savez_compressed(a.out, targets=targets, genes=genes, lfc=cell, call_lfc=call, **extra)
    per = head.sum(axis=1)
    print(f'{a.out.name}: consensus head median {int(np.median(per))} genes/target '
          f'(min {per.min()}, max {per.max()}), {flipped} incumbent signs flipped, sources {s.shape[0]}', flush=True)


if __name__ == '__main__':
    main()
