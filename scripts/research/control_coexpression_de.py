"""The untested idea: use the DESTINATION's own control cells to predict which genes respond
to a target, and in which direction.

Everything the campaign has tried in the DE channel transfers a response measured in some OTHER
cell line. All of it is stuck at chance (board fid raw 0.5147 against a 0.5126 baseline). But
each context ships 18,400 of its own control cells, and those carry a target-specific, context-
specific signal nothing else does: the covariance between a target gene and every other gene
across that population.

If gene g co-varies positively with target T in T's own context, knocking T down should pull g
down. This is cheap, it is specific to BOTH the context and the target, and unlike every source
screen it needs no other cell line to have measured T.

Scored against the official `compute_de` tables, on the quantities the board actually pays for:
sign accuracy over the reference-significant set, and the 90%-purity prefix depth that `reach`
walks. Depth is the obvious confound -- a deeply sequenced cell has more of everything -- so
arms with the top principal components projected out are measured alongside the raw one.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import numpy as np
import polars as pl
import scipy.sparse as sp

from vcc26 import challenge
from vcc26.atlas import ATLAS

SIG = DATA_ROOT / 'signatures'
DEST = {'orion_hct116': 'xatlas_hct116', 'orion_hek293t': 'xatlas_hek293t',
        'replogle_k562_gwps': 'replogle_k562_gwps', 'vcc2025_h1_full': 'vcc2025_h1',
        'replogle_rpe1': 'replogle_rpe1', 'replogle_k562_essential': 'replogle_k562_essential'}
ANCH_FID = (0.51259, 0.80912)
ANCH_REACH = (0.07875, 0.96620)
TOPK = (25, 50, 100, 200, 500)


def kstar(match, in_den, p0=0.9):
    nd, nm = np.cumsum(in_den), np.cumsum(match)
    with np.errstate(invalid='ignore'):
        pur = np.where(nd > 0, nm / np.maximum(nd, 1), np.nan)
    hit = np.flatnonzero((nd > 0) & (pur >= p0))
    return int(nd[hit[-1]]) if len(hit) else 0


def control_matrix(screen, max_cells=20000, seed=0):
    path = ATLAS / screen / 'controls.npz'
    if not path.exists():
        return None
    z = np.load(path)
    x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
    tot = np.asarray(x.sum(axis=1)).ravel()
    x = x[tot > 0]
    tot = tot[tot > 0]
    if x.shape[0] > max_cells:
        pick = np.random.default_rng(seed).choice(x.shape[0], max_cells, replace=False)
        x, tot = x[pick], tot[pick]
    y = (sp.diags(1e4 / tot) @ x).toarray().astype(np.float32)
    np.log1p(y, out=y)
    return y


def deflate(y, k):
    """Project out the top k principal components of the cell x gene matrix."""
    if k <= 0:
        return y
    rng = np.random.default_rng(0)
    om = rng.standard_normal((y.shape[1], k + 10), dtype=np.float32)
    q, _ = np.linalg.qr(y @ om)
    for _ in range(2):
        q, _ = np.linalg.qr(y @ (y.T @ q))
    _, _, vt = np.linalg.svd(q.T @ y, full_matrices=False)
    v = vt[:k]
    return y - (y @ v.T) @ v


def ref_sig(tag, min_sig=30):
    df = (pl.scan_parquet(SIG / f'{tag}.de.parquet')
          .filter(pl.col('sig') & pl.col('log2_fold_change').is_finite()
                  & (pl.col('log2_fold_change') != 0))
          .select('target', 'gene', 'log2_fold_change').collect())
    out = {}
    for t, sub in df.partition_by('target', as_dict=True).items():
        name = t[0] if isinstance(t, tuple) else t
        g = np.array(sub['gene'].to_list())
        keep = g != name
        if keep.sum() < min_sig:
            continue
        out[name] = (g[keep], sub['log2_fold_change'].to_numpy()[keep].astype(np.float64))
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--n-targets', type=int, default=200)
    p.add_argument('--deflate', default='0,1,3', help='PCs projected out, comma separated')
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261011/coexpression_de.json')
    a = p.parse_args()
    axis = challenge.axis()
    gpos = {g: i for i, g in enumerate(axis)}
    results = {}

    for dest, tag in DEST.items():
        if not (SIG / f'{tag}.de.parquet').exists():
            continue
        y0 = control_matrix(dest)
        if y0 is None:
            print(f'{dest:26s} no control cells, skipped', flush=True)
            continue
        ref = ref_sig(tag)
        if len(ref) < 20:
            print(f'{dest:26s} only {len(ref)} targets with a gate, skipped', flush=True)
            continue
        # most-expressed targets first: a target with no counts has no covariance to read
        expr = y0.mean(axis=0)
        cand = [t for t in ref if t in gpos and expr[gpos[t]] > 0.05]
        cand = sorted(cand, key=lambda t: -expr[gpos[t]])[:a.n_targets]
        if len(cand) < 20:
            print(f'{dest:26s} only {len(cand)} expressed targets, skipped', flush=True)
            continue
        res = {'n_targets': len(cand)}
        for nd in [int(x) for x in a.deflate.split(',')]:
            y = deflate(y0, nd)
            y = y - y.mean(axis=0, keepdims=True)
            sd = y.std(axis=0)
            good = sd > 1e-6
            ycn = np.zeros_like(y)
            ycn[:, good] = y[:, good] / sd[good]
            cols = np.array([gpos[t] for t in cand])
            # corr(target, every gene) = (1/n) * z_target^T z_gene
            C = (ycn[:, cols].T @ ycn) / y.shape[0]
            accs, reaches = [], []
            topk_acc = {k: [] for k in TOPK}
            for i, t in enumerate(cand):
                gnames, lr = ref[t]
                gi = np.array([gpos.get(g, -1) for g in gnames])
                m = (gi >= 0) & good[np.clip(gi, 0, None)]
                if m.sum() < 20:
                    continue
                v, l = C[i, gi[m]], lr[m]
                den = np.isfinite(l) & (l != 0) & (v != 0)
                if den.sum() < 20:
                    continue
                accs.append(float(np.mean(np.sign(v[den]) == np.sign(l[den]))))
                o = np.argsort(-np.abs(v))
                mt = den[o] & (np.sign(v[o]) == np.sign(l[o]))
                reaches.append(kstar(mt.astype(float), den[o].astype(float)) / len(l))
                for k in TOPK:
                    kk = min(k, len(o))
                    sel = o[:kk][den[o[:kk]]]
                    if len(sel):
                        topk_acc[k].append(float(np.mean(np.sign(v[sel]) == np.sign(l[sel]))))
            res[f'deflate{nd}'] = {
                'sign_acc': float(np.mean(accs)), 'reach': float(np.mean(reaches)),
                'topk': {str(k): float(np.mean(topk_acc[k])) for k in TOPK if topk_acc[k]}}
            r = res[f'deflate{nd}']
            print(f'{dest:24s} PCs-out {nd}: sign {r["sign_acc"]:.4f} '
                  f'(fid sc {(r["sign_acc"] - ANCH_FID[0]) / (ANCH_FID[1] - ANCH_FID[0]):+.3f})  '
                  f'reach {r["reach"]:.4f} '
                  f'(sc {(r["reach"] - ANCH_REACH[0]) / (ANCH_REACH[1] - ANCH_REACH[0]):+.3f})  '
                  f'top-k acc ' + ' '.join(f'{k}:{r["topk"].get(str(k), float("nan")):.3f}' for k in TOPK),
                  flush=True)
        results[dest] = res

    print('\n=== mean over destinations ===')
    for nd in [int(x) for x in a.deflate.split(',')]:
        key = f'deflate{nd}'
        vals = [v[key] for v in results.values() if key in v]
        if not vals:
            continue
        s = float(np.mean([v['sign_acc'] for v in vals]))
        r = float(np.mean([v['reach'] for v in vals]))
        print(f'  PCs-out {nd}: sign {s:.4f} (fid scaled {(s - ANCH_FID[0]) / (ANCH_FID[1] - ANCH_FID[0]):+.4f})  '
              f'reach {r:.4f} (scaled {(r - ANCH_REACH[0]) / (ANCH_REACH[1] - ANCH_REACH[0]):+.4f})  ' +
              '  '.join(f'top{k} {np.mean([v["topk"][str(k)] for v in vals if str(k) in v["topk"]]):.3f}'
                        for k in TOPK))
    a.out.write_text(json.dumps(results, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
