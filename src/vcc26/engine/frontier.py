"""Empirical power frontier: minimum |log2FC| detectable by the scoring DE test.

For a context's control pool, estimate m(cpm): the smallest injected |lfc| that a
400-cell bootstrap (vs the full control pool) detects as significant under the
scoring test (per-cell CPM-1e6, Wilcoxon rank-sum normal approx, BH within pert).

Method: pilot simulation on representative genes per cpm bin — inject a grid of
down-shifts via binomial thinning, run the rank-sum test once per (gene, lfc),
record p, and take the smallest |lfc| whose p falls below an effective BH threshold.
The BH threshold is approximated as alpha * K_expected / m_tests (conservative when
K_expected is small).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.stats import rankdata, norm


def _rank_sum_p(x_pert: np.ndarray, x_ctrl: np.ndarray) -> float:
    """Two-sided Wilcoxon rank-sum p (normal approximation with tie correction)."""
    n1, n2 = x_pert.size, x_ctrl.size
    allv = np.concatenate([x_pert, x_ctrl])
    r = rankdata(allv)
    r1 = r[:n1].sum()
    u = r1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    # tie correction
    _, counts = np.unique(allv, return_counts=True)
    tie = (counts**3 - counts).sum()
    n = n1 + n2
    var = n1 * n2 / 12.0 * ((n + 1) - tie / (n * (n - 1)))
    if var <= 0:
        return 1.0
    z = (u - mu) / np.sqrt(var)
    return float(2.0 * norm.sf(abs(z)))


def estimate_frontier(
    ctrl_csr: sp.csr_matrix,
    *,
    n_cells: int = 400,
    rng: np.random.Generator | None = None,
    cpm_bins: np.ndarray | None = None,
    lfc_grid: np.ndarray | None = None,
    genes_per_bin: int = 5,
    p_threshold: float = 0.05 * 100 / 6000.0,  # alpha * K_expected / m_tests (approx)
) -> tuple[np.ndarray, np.ndarray]:
    """Return (bin_centers_log10cpm, min_detectable_abs_lfc per bin).

    Bins with no detection across the grid get +inf (cannot make significant honestly).
    """
    rng = rng or np.random.default_rng(0)
    cpm_bins = cpm_bins if cpm_bins is not None else np.array([5, 10, 20, 50, 100, 300, 1000, 3000])
    lfc_grid = lfc_grid if lfc_grid is not None else np.array([0.15, 0.25, 0.35, 0.5, 0.7, 1.0, 1.5])

    rs = np.asarray(ctrl_csr.sum(axis=1, dtype=np.int64)).ravel().astype(np.float64)
    cpm = np.asarray(ctrl_csr.multiply(1e6 / rs[:, None]).mean(axis=0)).ravel()
    Xc = ctrl_csr.tocsc()

    # normalized control values per gene are reused across tests
    centers, frontier = [], []
    for lo, hi in zip(cpm_bins[:-1], cpm_bins[1:]):
        gsel = np.flatnonzero((cpm >= lo) & (cpm < hi))
        if gsel.size == 0:
            continue
        gsel = rng.choice(gsel, size=min(genes_per_bin, gsel.size), replace=False)
        min_lfc = np.inf
        for lfc in lfc_grid:
            f = 2.0 ** (-lfc)
            det = 0
            for g in gsel:
                col = np.asarray(Xc[:, g].todense()).ravel()
                ctrl_norm = col * (1e6 / rs)
                rows = rng.integers(0, ctrl_csr.shape[0], size=n_cells)
                pert_counts = rng.binomial(col[rows].astype(np.int64), f)
                # library size shifts slightly from thinning one gene: negligible; reuse rs
                pert_norm = pert_counts * (1e6 / rs[rows])
                p = _rank_sum_p(pert_norm, ctrl_norm)
                det += p < p_threshold
            if det / gsel.size >= 0.8:
                min_lfc = lfc
                break
        centers.append(np.log10((lo * hi) ** 0.5))
        frontier.append(min_lfc)
    return np.array(centers), np.array(frontier)


def frontier_fn(centers: np.ndarray, frontier: np.ndarray):
    """Interpolating callable m(cpm) -> min detectable |lfc| (inf outside coverage)."""

    def m(cpm_values: np.ndarray) -> np.ndarray:
        lx = np.log10(np.clip(cpm_values, 1e-9, None))
        finite = np.isfinite(frontier)
        if finite.sum() == 0:
            return np.full_like(lx, np.inf)
        out = np.interp(lx, centers[finite], frontier[finite],
                        left=np.inf, right=frontier[finite][-1])
        return out

    return m
