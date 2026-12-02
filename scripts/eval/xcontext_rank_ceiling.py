"""Track B, step 1: how much of a NEVER-SEEN context's response energy lives in a low-rank
program basis built from other contexts?

Any model that predicts in a shared program space is capped by this number, so it is worth
measuring before building one. Three candidate bases, all leakage-free for the held-out context:

  src_svd   top-K right singular vectors of the OTHER screens' responses (unit rows)
  ctrl_pca  top-K principal components of the held-out context's OWN control cells
            (allowed: A/B/C ship 18,400 control cells, so this is available at prediction time)
  both      the two spans concatenated and orthonormalised

Scoring is split-half and therefore honest: with independent halves A, B of the held-out
context, <P A, B> / <A, B> is an unbiased estimate of ||P d_true||^2 / ||d_true||^2 -- the
share of the noise-free response the span can represent. The projector never touches the
held-out context's perturbation data, so there is nothing to leak.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import numpy as np
import scipy.sparse as sp

from vcc26.atlas import ATLAS
from xcontext_gate import Corpus, unit

KS = (16, 32, 64, 128, 256, 512, 1024)


def randomized_rsv(M, k, seed=0, power=2, device=None):
    """Top-k right singular vectors of M (rows x genes), float32 in, float64 out.

    Runs on the 3090 when one is available: this is the hot loop of every gate experiment and
    a single pass on a (24000 x 18106) block measures 3.1 s on the i9 against 0.2 s on the GPU.
    Falls back to numpy when CUDA is absent or the block does not fit in device memory, and the
    two paths agree to float32 precision (the subspace is the same; only the RNG draw differs).
    """
    want = device or ('cuda' if _cuda_ok(M, k) else 'cpu')
    if want == 'cuda':
        import torch
        g = torch.Generator(device='cuda').manual_seed(seed)
        x = torch.as_tensor(np.ascontiguousarray(M, dtype=np.float32), device='cuda')
        om = torch.randn(x.shape[1], k + 20, generator=g, device='cuda', dtype=torch.float32)
        q, _ = torch.linalg.qr(x @ om)
        for _ in range(power):
            q, _ = torch.linalg.qr(x @ (x.T @ q))
        _, _, vt = torch.linalg.svd(q.T @ x, full_matrices=False)
        out = vt[:k].double().cpu().numpy()
        del x, om, q, vt
        torch.cuda.empty_cache()
        return np.ascontiguousarray(out)
    rng = np.random.default_rng(seed)
    om = rng.standard_normal((M.shape[1], k + 20), dtype=np.float32)
    q, _ = np.linalg.qr(M @ om)
    for _ in range(power):
        q, _ = np.linalg.qr(M @ (M.T @ q))
    _, _, vt = np.linalg.svd(q.T @ M, full_matrices=False)
    return np.ascontiguousarray(vt[:k], dtype=np.float64)


def _cuda_ok(M, k):
    """CUDA is usable and the block plus its workspace fits with room to spare."""
    try:
        import torch
    except ImportError:
        return False
    if not torch.cuda.is_available():
        return False
    # below a few hundred million elements the CUDA warm-up costs more than the matmul saves
    if M.shape[0] * M.shape[1] < 60_000_000:
        return False
    free, _ = torch.cuda.mem_get_info()
    need = 4 * (M.shape[0] * M.shape[1] + 2 * M.shape[1] * (k + 20) + 2 * M.shape[0] * (k + 20))
    return need * 2.5 < free


def control_pcs(screen, genes, k, seed=0):
    path = ATLAS / screen / 'controls.npz'
    if not path.exists():
        return None
    z = np.load(path)
    x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
    if x.shape[0] < 500:
        return None
    tot = np.asarray(x.sum(axis=1)).ravel()
    x = x[tot > 0]
    tot = tot[tot > 0]
    y = (sp.diags(5e4 / tot) @ x[:, genes]).toarray().astype(np.float32)
    np.log1p(y, out=y)
    y -= y.mean(axis=0, keepdims=True)
    return randomized_rsv(y, min(k, y.shape[0] - 1), seed=seed)


def share_in_span(basis, A, B):
    """<P A, B> / <A, B> with P the orthogonal projector onto the rows of `basis`."""
    den = float(np.einsum('ij,ij->i', A, B).sum())
    if den <= 0:
        return float('nan')
    PA = (A @ basis.T) @ basis
    return float(np.einsum('ij,ij->i', PA, B).sum()) / den


_RESP_CACHE: dict = {}


def responsive(c, dest, genes, n, chunk=6000):
    """Targets of `dest` ranked by disattenuated energy <A, B>, most responsive first.

    Cached per screen on that screen's OWN gene mask: recomputing it for every
    (destination, source) pair meant 165 full-screen scans and dominated the runtime, and the
    order barely moves when the gene set changes.
    """
    if dest not in _RESP_CACHE:
        own = np.flatnonzero(c.mask(dest))
        r = c.rows(dest)
        allt = [t for t in c.targets if t in r]
        en = []
        for i in range(0, len(allt), chunk):
            A, B = c.halves(dest, allt[i:i + chunk], own)
            en.append(np.einsum('ij,ij->i', A, B))
        en = np.concatenate(en)
        _RESP_CACHE[dest] = [allt[i] for i in np.argsort(-en)]
    return _RESP_CACHE[dest][:n]


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--n-eval', type=int, default=300)
    p.add_argument('--n-dict-rows', type=int, default=24000)
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()
    c = Corpus(a.corpus)
    kmax = max(KS)
    rows = []

    for dest in c.screens:
        genes = np.flatnonzero(c.mask(dest))
        tg = responsive(c, dest, genes, a.n_eval)
        if len(tg) < 50:
            print(f'{dest:26s} skipped ({len(tg)} targets)', flush=True)
            continue
        A, B = c.halves(dest, tg, genes)

        # --- dictionary from the allowed sources only
        srcs = c.allowed_sources(dest)
        per = max(1, a.n_dict_rows // max(len(srcs), 1))
        stack = []
        for s in srcs:
            st = responsive(c, s, genes, per)
            if len(st) < 20:
                continue
            Sa, Sb = c.halves(s, st, genes)
            M = (Sa + Sb) / 2
            sm = c.mask(s)[genes]
            M[:, ~sm] = 0.0
            stack.append(unit(M).astype(np.float32))
        M = np.concatenate(stack, axis=0)
        U = randomized_rsv(M, min(kmax, M.shape[0] - 1, M.shape[1] - 1))
        del M, stack

        P = control_pcs(dest, genes, kmax)
        row = {'dest': dest, 'family': c.screens[dest]['family'], 'n_eval': len(tg),
               'n_sources': len(srcs)}
        for k in KS:
            row[f'src_svd_{k}'] = share_in_span(U[:k], A, B)
            if P is not None and k <= len(P):
                row[f'ctrl_pca_{k}'] = share_in_span(P[:k], A, B)
        if P is not None:
            kk = min(512, len(P), len(U))
            q, _ = np.linalg.qr(np.vstack([U[:kk], P[:kk]]).T)
            row['both_1024'] = share_in_span(np.ascontiguousarray(q.T), A, B)
        rows.append(row)
        print(f'{dest:26s} ' + '  '.join(
            f'K{k}: src {row[f"src_svd_{k}"]:.3f}' +
            (f' / ctrl {row[f"ctrl_pca_{k}"]:.3f}' if f'ctrl_pca_{k}' in row else '')
            for k in (64, 256, 1024) if f'src_svd_{k}' in row), flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    print('\n=== mean share of held-out response energy inside the span ===')
    cols = [f'src_svd_{k}' for k in KS] + [f'ctrl_pca_{k}' for k in KS if f'ctrl_pca_{k}' in df]
    cols += ['both_1024'] if 'both_1024' in df else []
    print(df[cols].mean().round(4).to_string())
    out = a.out or (a.corpus / 'rank_ceiling.csv')
    df.to_csv(out, index=False)
    print('\nwrote', out)


if __name__ == '__main__':
    main()
