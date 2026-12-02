"""Per-entry evidence weighting between the two shipped corpora, scored offline.

`TransferLibrary` loads only `log2_fold_change` and `sig`, so the per-(target, gene)
precision sitting in each corpus's `p_value` column is discarded at load time. The
refuted `corpus_weights` experiment was a per-CORPUS scalar -- the same weight at every
entry -- which cannot reallocate weight between two sources that disagree about one gene.
This sweeps w_s(t,g) = |z_s(t,g)|^gamma, with gamma=0 reproducing the shipped equal-weight
mean exactly, so the incumbent is nested inside the family.

Scored offline against the H1 fixture's own `de_real` table, in TWO spaces:
  * log2FC, which is what we build in;
  * the scorer's pseudobulk space log1p(CPM/20) -- `bulk_target_sum: 50000` over a CPM axis
    pins the effective pseudocount at 20 CPM -- which is what pds and mse actually read.
No cells are emitted and the official scorer is not run: this is a direction screen, and a
survivor still has to clear emitted-cell confirmation on three contexts.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse
import numpy as np
import polars as pl
from scipy.stats import norm

DATA = DATA_ROOT
SIG = DATA / 'signatures'
TS = 20.0          # scorer pseudocount, in CPM
CORPORA = ['replogle_k562_gwps', 'xatlas_hct116']


def truth(arm: Path):
    """Real H1 effects in both spaces, plus the control CPM the scorer gated on."""
    r = pl.read_parquet(arm / 'score/de_real.parquet').select(
        'target', 'feature', 'ref_mean', 'target_mean', 'log2_fold_change')
    targets = np.array(sorted(r['target'].unique().to_list()))
    genes = np.array(sorted(r['feature'].unique().to_list()))
    ti = {t: i for i, t in enumerate(targets)}
    gi = {g: i for i, g in enumerate(genes)}
    ri = np.array([ti[t] for t in r['target']])
    ci = np.array([gi[g] for g in r['feature']])
    lfc = np.zeros((len(targets), len(genes)))
    cpm = np.zeros_like(lfc)
    pert = np.zeros_like(lfc)
    lfc[ri, ci] = r['log2_fold_change'].to_numpy()
    cpm[ri, ci] = r['ref_mean'].to_numpy()
    pert[ri, ci] = r['target_mean'].to_numpy()
    return targets, genes, lfc, np.log1p(pert / TS) - np.log1p(cpm / TS), cpm


def load(corpus, targets, genes):
    """(lfc, |z|) for one corpus on the fixture's target x gene grid."""
    ti = {t: i for i, t in enumerate(targets)}
    gi = {g: i for i, g in enumerate(genes)}
    f = (pl.scan_parquet(SIG / f'{corpus}.de.parquet')
           .filter(pl.col('target').is_in(list(targets)) & pl.col('gene').is_in(list(genes)))
           .select('target', 'gene', 'log2_fold_change', 'p_value').collect())
    lfc = np.zeros((len(targets), len(genes)))
    z = np.zeros_like(lfc)
    have = np.zeros_like(lfc, dtype=bool)
    ri = np.array([ti[t] for t in f['target']], dtype=np.intp)
    ci = np.array([gi[g] for g in f['gene']], dtype=np.intp)
    v = f['log2_fold_change'].to_numpy().astype(float)
    p = np.clip(f['p_value'].to_numpy().astype(float), 1e-300, 1.0)
    lfc[ri, ci] = v
    # two-sided p -> |z|. A p of 1 gives z=0, i.e. no evidence, i.e. zero weight at gamma>0.
    z[ri, ci] = np.abs(norm.isf(p / 2.0))
    have[ri, ci] = np.isfinite(v)
    return lfc, z, have


def combine(parts, gamma):
    num = np.zeros_like(parts[0][0])
    den = np.zeros_like(num)
    for lfc, z, have in parts:
        w = np.where(have, 1.0 if gamma == 0 else np.power(np.maximum(z, 0.0), gamma), 0.0)
        num += w * lfc
        den += w
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0)


def percos(a, b):
    n = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    ok = n > 0
    return np.divide((a * b).sum(1), n, out=np.zeros(len(a)), where=ok)[ok]


def pds(pred, real):
    """Retrieval: fraction of the panel each target's prediction beats on cosine distance."""
    pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    rn = real / np.maximum(np.linalg.norm(real, axis=1, keepdims=True), 1e-12)
    d = 1.0 - pn @ rn.T                      # rows: prediction, cols: candidate truth
    live = np.linalg.norm(pred, axis=1) > 0
    out = []
    for i in np.flatnonzero(live):
        rank = int((d[i] < d[i, i]).sum())
        out.append(1.0 - rank / d.shape[1])
    return np.array(out)


def main(a):
    targets, genes, real_lfc, real_u, cpm = truth(a.arm)
    print(f'H1 truth: {len(targets)} targets x {len(genes)} genes')
    parts = [load(c, targets, genes) for c in CORPORA]
    for c, (l, z, h) in zip(CORPORA, parts):
        print(f'  {c:22s} covers {h.any(1).sum():3d} targets, {h.sum() / max(h.any(1).sum(), 1):8.0f} genes/target, '
              f'median |z| {np.median(z[h]):.3f}')
    scale = np.log(2.0) * cpm / (TS + cpm)   # d log1p(CPM/20) / d log2FC, at the control level
    print(f'\n{"gamma":>6} {"cos_lfc":>9} {"cos_scorer":>11} {"pds":>8}   notes')
    for g in a.gammas:
        pred = combine(parts, g)
        cl = percos(pred, real_lfc).mean()
        cu = percos(pred * scale, real_u).mean()
        p = pds(pred * scale, real_u).mean()
        print(f'{g:6.2f} {cl:9.4f} {cu:11.4f} {p:8.4f}   {"<- shipped equal weight" if g == 0 else ""}')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--arm', type=Path,
                   default=DATA / 'campaign/20260930/bundle_shipped/arms/sh_g09_a100-76adc2788be4')
    p.add_argument('--gammas', type=float, nargs='+', default=[0.0, 0.5, 1.0, 1.5, 2.0, 3.0])
    main(p.parse_args())
