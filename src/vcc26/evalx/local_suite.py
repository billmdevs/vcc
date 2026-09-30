"""Compute pds, mse and nmae from EFFECT matrices, on the board's scale.

This is the tool the campaign has been missing. `pds_cosine` is our largest member and it was
only ever observable by emitting 400 cells per perturbation and running the official scorer --
about 40 minutes per configuration -- so every pds regression this round (pooling -0.155, the
third corpus -0.058, the corpus swap -0.131, the k562 down-weight -0.010) was discovered after
the fact rather than avoided. Reading cell-eval2's own definition, none of that is necessary for
a ranking: pds is a retrieval score over the effect matrix.

    pds_p = 1 - rank_p / D

with rank_p the number of OTHER perturbations whose real effect is closer (cosine) to our
predicted effect for p than p's own real effect is, and D the number of competitors. So it needs
only the predicted and true effect matrices, which is what a transfer experiment already has.

That matters beyond speed. All three 2025 podium teams optimised against the metric suite rather
than against accuracy -- 1st place a fused PDS+DES+MAE loss, 2nd place "explicitly metric-driven",
3rd place a global scaling "optimized for PDS" -- and this round measured why that is the right
call: transfer cosine and pds are ANTI-correlated across source configurations, so tuning on
accuracy reliably buys a member we already have at the cost of the member we cannot afford.

Members here are the three that are functions of the profile. fid/reach/jac depend on Wilcoxon
significance of emitted cells and stay with the emitter's own levers (`calls`, `push`, `grade`).
"""
from __future__ import annotations

import numpy as np

from vcc26.evalx.board import ANCHORS


def scale(member: str, raw: float) -> float:
    b, r = ANCHORS[member]
    s = (raw - b) / (r - b)
    return min(max(s, 0.0), 1.0) if member == 'mse' else s


def pds_raw(pred, real):
    """cell-eval2's `pds_cosine` over effect matrices: mean of `1 - rank/D`.

    Cosine distance, own row's match column found by position. Rows of either matrix that are
    all zero have undefined cosine; they are scored as rank D (worst), which is what a
    prediction carrying no signal earns rather than a free pass.
    """
    pred = np.asarray(pred, dtype=np.float64)
    real = np.asarray(real, dtype=np.float64)
    pn = np.linalg.norm(pred, axis=1)
    rn = np.linalg.norm(real, axis=1)
    sim = pred @ real.T
    denom = np.maximum(pn[:, None] * rn[None, :], 1e-300)
    dist = 1.0 - sim / denom
    dist[~np.isfinite(dist)] = np.inf
    n = real.shape[0]
    D = n - 1
    if D <= 0:
        return 1.0
    out = np.empty(pred.shape[0])
    for i in range(pred.shape[0]):
        row = dist[i]
        match = row[i]
        if not np.isfinite(match) or pn[i] <= 0:
            out[i] = 1.0 - D / D
            continue
        n_less = int(np.count_nonzero(row < match))
        n_equal = int(np.count_nonzero(row == match))
        rank = n_less + (n_equal - 1) / 2.0
        out[i] = 1.0 - rank / D
    return float(out.mean())


def mse_raw(pred, truth_a, truth_b):
    """Noise-corrected `E||dhat - d||^2 / E||d||^2`; 1.0 = predicting the control.

    The cross term between independent halves is unbiased for the squared error against the
    TRUE effect, so neither side carries the reference's sampling noise.
    """
    num = float(np.einsum('pg,pg->p', pred - truth_a, pred - truth_b).mean())
    den = float(np.einsum('pg,pg->p', truth_a, truth_b).mean())
    return num / den


def nmae_raw(pred, truth, n_sig=120):
    """`sum|pred - truth| / sum|truth|` over the reference's strongest genes -- the set the
    official member is read over. Validated to 4 decimals against the scorer previously."""
    sig = np.argsort(-np.abs(truth), axis=1)[:, :n_sig]
    rows = np.arange(truth.shape[0])[:, None]
    p, t = pred[rows, sig], truth[rows, sig]
    return float(np.abs(p - t).sum() / max(np.abs(t).sum(), 1e-12))


def suite(pred, truth_a, truth_b, *, n_sig=120, weights=(1.0, 1.0, 1.0)):
    """The three profile members, raw and board-scaled, plus their weighted sum."""
    truth = (truth_a + truth_b) / 2.0
    raw = {'pds': pds_raw(pred, truth), 'mse': mse_raw(pred, truth_a, truth_b),
           'nmae': nmae_raw(pred, truth, n_sig)}
    sc = {k: scale(k, v) for k, v in raw.items()}
    w = dict(zip(('pds', 'mse', 'nmae'), weights))
    sc['sum'] = sum(w[k] * sc[k] for k in ('pds', 'mse', 'nmae'))
    # between-target cosine: the constraint pooling violated. Real responses measure ~0.0125.
    N = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    C = N @ N.T
    sc['between'] = float(C[~np.eye(len(C), dtype=bool)].mean())
    return raw, sc
