"""Fast held-out-context metrics in scored space for deterministic effect predictions.

pds follows the official definition exactly: cosine distance of each predicted effect
to every measured effect with all panel target genes removed, scored by midrank.
The expression error is the noise-corrected panel ratio for a prediction without
its own sampling noise: sum(|d_hat - d|^2 - var(d)) / sum(|d|^2 - var(d)), with each
perturbation's own target gene excluded. These are development proxies; candidates
are confirmed with the official scorer on generated cells.
"""
from __future__ import annotations

import numpy as np


def pds(pred, real, exclude):
    """Mean over perturbations of 1 - k/(n-1), ties at midrank; exclude is a gene mask."""
    keep = ~np.asarray(exclude, bool)
    p, r = np.asarray(pred)[:, keep], np.asarray(real)[:, keep]
    pn, rn = np.linalg.norm(p, axis=1), np.linalg.norm(r, axis=1)
    sim = (p @ r.T) / np.outer(np.where(pn > 0, pn, 1.0), np.where(rn > 0, rn, 1.0))
    d = 1.0 - sim
    d[pn == 0, :] = 1.0
    d[:, rn == 0] = 1.0
    own = np.diag(d)[:, None]
    k = (d < own).sum(axis=1) + 0.5 * ((d == own).sum(axis=1) - 1)
    return float(np.mean(1.0 - k / (len(p) - 1)))


def mse_ratio(pred, real, variance, own_gene):
    """Noise-corrected panel error ratio; own_gene[i] is row i's target column or -1."""
    pred, real, variance = (np.array(x, dtype=np.float64) for x in (pred, real, variance))
    rows = np.flatnonzero(np.asarray(own_gene) >= 0)
    cols = np.asarray(own_gene)[rows]
    for m in (pred, real, variance):
        m[rows, cols] = 0.0
    noise = variance.sum(axis=1)
    numerator = ((pred - real) ** 2).sum(axis=1) - noise
    denominator = (real ** 2).sum(axis=1) - noise
    return float(numerator.sum() / denominator.sum())


def optimal_scale(pred, real, variance, own_gene):
    """Global multiplier minimizing the noise-corrected error, and the error it attains."""
    pred, real = np.array(pred, dtype=np.float64), np.array(real, dtype=np.float64)
    rows = np.flatnonzero(np.asarray(own_gene) >= 0)
    cols = np.asarray(own_gene)[rows]
    pred[rows, cols] = 0.0
    real[rows, cols] = 0.0
    energy = float((pred ** 2).sum())
    alpha = float((pred * real).sum() / energy) if energy > 0 else 0.0
    return max(alpha, 0.0), mse_ratio(max(alpha, 0.0) * pred, real, variance, own_gene)


def pooled_cosine(pred, real, variance):
    """Cosine of predicted and measured effects with the measured norm noise-corrected."""
    pred, real = np.asarray(pred, dtype=np.float64), np.asarray(real, dtype=np.float64)
    signal = max(float((real ** 2).sum() - np.asarray(variance).sum()), 1e-12)
    energy = float((pred ** 2).sum())
    return float((pred * real).sum() / np.sqrt(energy * signal)) if energy > 0 else 0.0
