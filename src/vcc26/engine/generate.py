"""Count-generation engine v0: bootstrap real NTC cells, apply per-gene LFC shifts.

Down-effects (factor f<1): binomial thinning  x' ~ Binom(x, f)   (exactly count-consistent)
Up-effects   (factor f>1): Poisson top-up     x' = x + Pois(x*(f-1))  (NB-ish, integral)

Every perturbation gets an INDEPENDENT bootstrap draw of control cells (mse ρ-trap:
identical cell sets across perts forfeit the sampling correction). Output is integer
counts, sparse CSR, per-cell totals capped.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

MAX_COUNTS_PER_CELL = 1_000_000


def generate_cells(
    ctrl_csr: sp.csr_matrix,
    lfc: np.ndarray,
    *,
    n_cells: int = 400,
    rng: np.random.Generator,
    max_abs_lfc: float = 8.0,
) -> sp.csr_matrix:
    """Generate n_cells predicted cells for ONE perturbation.

    ctrl_csr: control cells (n_ctrl x n_genes) raw counts, CSR.
    lfc: per-gene log2 fold change to encode (0 = unchanged). NaN treated as 0.
    """
    n_ctrl, n_genes = ctrl_csr.shape
    assert lfc.shape == (n_genes,)
    lfc = np.nan_to_num(lfc, nan=0.0, posinf=max_abs_lfc, neginf=-max_abs_lfc)
    lfc = np.clip(lfc, -max_abs_lfc, max_abs_lfc)
    factor = np.exp2(lfc).astype(np.float64)

    rows = rng.integers(0, n_ctrl, size=n_cells)
    X = ctrl_csr[rows].astype(np.int32).tocsr()  # independent bootstrap draw

    changed = np.flatnonzero(np.abs(lfc) > 1e-6)
    if changed.size:
        Xc = X.tocsc()
        fchg = factor[changed]
        for j, f in zip(changed, fchg):
            s, e = Xc.indptr[j], Xc.indptr[j + 1]
            if s == e:
                continue
            vals = Xc.data[s:e]
            if f < 1.0:
                Xc.data[s:e] = rng.binomial(vals, f).astype(np.int32)
            else:
                Xc.data[s:e] = (vals + rng.poisson(vals * (f - 1.0))).astype(np.int32)
        X = Xc.tocsr()
        X.eliminate_zeros()

    # cap per-cell totals (rarely binds at 20k UMI depth)
    totals = np.asarray(X.sum(axis=1, dtype=np.int64)).ravel()
    over = np.flatnonzero(totals > MAX_COUNTS_PER_CELL)
    for i in over:
        s, e = X.indptr[i], X.indptr[i + 1]
        scale = MAX_COUNTS_PER_CELL / totals[i]
        X.data[s:e] = np.floor(X.data[s:e] * scale).astype(np.int32)
    if over.size:
        X.eliminate_zeros()
    return X


def assemble_prediction(
    per_pert: dict[str, sp.csr_matrix],
    gene_names: np.ndarray,
    *,
    context: str | None = None,
):
    """Stack per-pert cell blocks into one AnnData with target_gene (+context) obs."""
    import anndata as adlib
    import pandas as pd

    mats, targets = [], []
    for tgt, m in per_pert.items():
        mats.append(m)
        targets.extend([tgt] * m.shape[0])
    X = sp.vstack(mats).tocsr()
    X.sort_indices()
    obs = pd.DataFrame({"target_gene": pd.Categorical(targets)})
    if context is not None:
        obs["context"] = pd.Categorical([context] * X.shape[0])
    obs.index = [f"c{i:07d}" for i in range(X.shape[0])]
    adata = adlib.AnnData(X.astype(np.float32), obs=obs)
    adata.var_names = gene_names
    return adata
