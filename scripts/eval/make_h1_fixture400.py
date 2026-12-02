"""Depth-matched H1 fixture: 400 cells/pert, controls 46x400-like pool, ~20k median UMI.

Mirrors the challenge reference statistics (400 cells/pert, median ~20k UMI, 18,400-control
pool) so LOCO anchors (n_real, replicate noise) sit in the challenge regime rather than the
deep-H1 regime. Thinning is binomial per entry — exact count-model downsampling.

Output: data/loco/h1_fix400/real.h5ad
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import numpy as np
import scipy.sparse as sp
import anndata as ad

SRC = str(DATA_ROOT / "raw/vcc2025/adata_Training.h5ad")
OUT = str(DATA_ROOT / "loco/h1_fix400/real.h5ad")
TARGET_MEDIAN_UMI = 20_000
N_PER_PERT = 400
N_CTRL = 18_400
SEED = 0


def main() -> int:
    rng = np.random.default_rng(SEED)
    adata = ad.read_h5ad(SRC)
    labels = adata.obs["target_gene"].astype(str).to_numpy()
    keep_rows = []
    for tgt in sorted(set(labels)):
        rows = np.flatnonzero(labels == tgt)
        n = N_CTRL if tgt == "non-targeting" else N_PER_PERT
        if rows.size < n:
            print(f"  {tgt}: only {rows.size} cells (<{n}), keeping all")
            keep_rows.append(rows)
        else:
            keep_rows.append(rng.choice(rows, size=n, replace=False))
    keep = np.sort(np.concatenate(keep_rows))
    sub = adata[keep].copy()
    del adata

    X = sp.csr_matrix(sub.X).astype(np.int64)
    totals = np.asarray(X.sum(axis=1)).ravel()
    med = float(np.median(totals))
    p = min(1.0, TARGET_MEDIAN_UMI / med)
    print(f"cells {X.shape[0]}, median UMI {med:.0f} -> thinning p={p:.3f}")
    if p < 1.0:
        X.data = rng.binomial(X.data, p)
        X.eliminate_zeros()
    sub.X = X.astype(np.float32)
    new_tot = np.asarray(sub.X.sum(axis=1)).ravel()
    print(f"post-thin median UMI {np.median(new_tot):.0f}")
    from pathlib import Path

    Path(OUT).parent.mkdir(parents=True, exist_ok=True)
    sub.write_h5ad(OUT)
    print(f"wrote {OUT}: {sub.shape}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
