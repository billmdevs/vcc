"""Borrow strength across functionally similar targets to denoise the source estimates.

Measured on the challenge panel, a source screen reproduces ITSELF at split-half reliability
0.04-0.10, while the disattenuated conservation between contexts is 0.23-0.39. So essentially
all of the transfer loss is estimation noise on a single target's ~150 cells, not biology, and
the way to spend that observation is to stop estimating each target alone.

DepMap co-dependency is the pooling kernel: genes whose CRISPR essentiality profiles correlate
across ~1,100 lines sit in the same complex or pathway and move their transcriptome the same
way. It is also the prior X-Cell's ablation found most load-bearing. Crucially it is measured
OUTSIDE the perturbation data, so pooling by it cannot leak the held-out context's own
responses -- the failure mode that twice produced a fake win in this campaign.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse, csv, re, sys

import numpy as np

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from shrink_profile import deltas, measured_mask   # noqa: E402

DEPMAP = DATA_ROOT / 'raw/depmap/CRISPRGeneEffect.csv'
CACHE = DATA_ROOT / 'cache/depmap_effect.npz'


def load_depmap():
    if CACHE.exists():
        with np.load(CACHE, allow_pickle=True) as z:
            return z['genes'].astype(str), z['X']
    import pandas as pd
    df = pd.read_csv(DEPMAP, index_col=0)
    names = np.array([re.sub(r'\s*\(\d+\)$', '', c) for c in df.columns], dtype=object)
    X = df.to_numpy(dtype=np.float32)
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE, genes=names.astype(str), X=X)
    return names.astype(str), X


def codep(panel, pool, genes, X):
    """corr between each panel gene and each pool gene over cell lines, NaNs dropped pairwise-ish."""
    index = {g: j for j, g in enumerate(genes)}
    pj = [index.get(g, -1) for g in panel]
    qj = [index.get(g, -1) for g in pool]
    good = np.isfinite(X)
    Xf = np.where(good, X, 0.0)
    # column-standardise using only observed entries
    n = good.sum(axis=0).astype(np.float64)
    mu = Xf.sum(axis=0) / np.maximum(n, 1)
    Xc = np.where(good, X - mu[None, :], 0.0)
    sd = np.sqrt((Xc ** 2).sum(axis=0) / np.maximum(n - 1, 1))
    Z = Xc / np.maximum(sd, 1e-9)[None, :]
    def take(js):
        out = np.zeros((Z.shape[0], len(js)), dtype=np.float32)
        for k, j in enumerate(js):
            if j >= 0:
                out[:, k] = Z[:, j]
        return out
    A, B = take(pj), take(qj)
    denom = np.maximum(np.sqrt((A != 0).sum(axis=0))[:, None] * np.sqrt((B != 0).sum(axis=0))[None, :], 1.0)
    return (A.T @ B) / denom * 1.0


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held-out', default='orion_hek293t')
    p.add_argument('--sources', default='orion_hct116,replogle_k562_gwps')
    p.add_argument('--gammas', default='0,1,2,4,8')
    p.add_argument('--topk', default='0,5,20,50,200')
    a = p.parse_args()
    genes_axis = [r[0] for r in csv.reader(open(DATA_ROOT / 'challenge2026/gene_names.csv'))]
    if genes_axis[0].lower() in ('gene', 'gene_name', 'gene_names'):
        genes_axis = genes_axis[1:]
    with np.load(DATA_ROOT / 'submissions/20260912_deseq_confident/effects/A.npz',
                 allow_pickle=True) as f:
        panel = set(f['targets'].astype(str).tolist())

    names = [a.held_out] + a.sources.split(',')
    mask = np.ones(len(genes_axis), dtype=bool)
    for nm in names:
        mask &= measured_mask(nm)
    held = deltas(a.held_out, genes_axis, mask)
    srcs = {s: deltas(s, genes_axis, mask) for s in a.sources.split(',')}
    shared = sorted(t for t in held if t in panel)
    TA = np.array([held[t][0] for t in shared])
    TB = np.array([held[t][1] for t in shared])
    print(f'held out {a.held_out}; {len(shared)} challenge-panel targets; '
          f'{int(mask.sum())} common genes')

    dm_genes, X = load_depmap()
    print(f'depmap {X.shape[0]} lines x {X.shape[1]} genes')

    def cosine(P):
        num = np.einsum('pg,pg->p', P, (TA + TB) / 2.0).mean()
        return float(num / np.sqrt(float((P ** 2).sum(axis=1).mean()) *
                                   float(np.einsum('pg,pg->p', TA, TB).mean())))

    print(f'\n{"arm":34s} {"cosine":>9s}  {"1-c^2":>8s} {"1-2c":>8s}')
    # baseline: per-target transfer, averaged over sources that measured it
    base = []
    for t in shared:
        got = [s[t] for s in srcs.values() if t in s]
        base.append(np.mean([(x[0] + x[1]) / 2.0 for x in got], axis=0) if got
                    else np.zeros(int(mask.sum())))
    base = np.array(base)
    cb = cosine(base)
    print(f'{"per-target transfer (current)":34s} {cb:+9.4f}  {1-cb*cb:8.4f} {1-2*cb:8.4f}')

    pooled_by_source, gamma_used = {}, 2.0
    for sname, s in srcs.items():
        pool = sorted(s)
        M = np.array([(s[u][0] + s[u][1]) / 2.0 for u in pool])
        C = codep(shared, pool, dm_genes, X)
        W = np.clip(C, 0.0, None).astype(np.float64) ** gamma_used
        pooled_by_source[sname] = (W @ M) / np.maximum(W.sum(axis=1, keepdims=True), 1e-9)
    combo = np.mean(list(pooled_by_source.values()), axis=0)
    cc = cosine(combo)
    print(f'{"POOLED, both sources (g2)":34s} {cc:+9.4f}  {1-cc*cc:8.4f} {1-2*cc:8.4f}')
    # empirical-Bayes style blend: the per-target estimate is noisy, the pooled one is biased
    for w in [0.0, 0.1, 0.2, 0.3, 0.5, 0.7]:
        # put both on a common scale first, else the blend is a scale sweep in disguise
        bn = base / max(np.sqrt((base ** 2).sum(axis=1).mean()), 1e-9)
        cn = combo / max(np.sqrt((combo ** 2).sum(axis=1).mean()), 1e-9)
        cv = cosine(w * bn + (1 - w) * cn)
        print(f'{f"blend {w:.1f}*per-target + {1-w:.1f}*pooled":34s} {cv:+9.4f}  {1-cv*cv:8.4f} {1-2*cv:8.4f}')
    print()

    for sname, s in srcs.items():
        pool = sorted(s)
        M = np.array([(s[u][0] + s[u][1]) / 2.0 for u in pool])
        C = codep(shared, pool, dm_genes, X)
        for gamma in [float(g) for g in a.gammas.split(',')]:
            for topk in [int(k) for k in a.topk.split(',')]:
                W = np.clip(C, 0.0, None).astype(np.float64)
                if topk:
                    cut = np.partition(W, -topk, axis=1)[:, -topk][:, None]
                    W = np.where(W >= cut, W, 0.0)
                W = W ** gamma if gamma else (W > 0).astype(np.float64)
                rs = W.sum(axis=1, keepdims=True)
                P = (W @ M) / np.maximum(rs, 1e-9)
                c = cosine(P)
                print(f'{sname[:14]+f" pool g{gamma:g} top{topk}":34s} {c:+9.4f}  {1-c*c:8.4f} {1-2*c:8.4f}')
