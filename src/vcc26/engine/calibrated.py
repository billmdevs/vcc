"""Empirical-Bayes gamma-Poisson generator, with compositional calibration.

Posterior rates retain each sampled cell's residual structure, but technical
zeros can express. Prior strength is estimated from visible control dispersion.
No evaluation cells or significance thresholds enter this generator.
"""
from __future__ import annotations
import numpy as np
import scipy.sparse as sp


class CalibratedGenerator:
    def __init__(self, controls):
        self.controls = sp.csr_matrix(controls, dtype=np.int32)
        totals = np.asarray(self.controls.sum(axis=1)).ravel().astype(float)
        if (totals <= 0).any():
            raise ValueError("Empty control cell")
        self.median_depth = float(np.median(totals))
        self.depths = totals
        depth_factor = totals / self.median_depth
        normalized = self.controls.multiply(1.0 / depth_factor[:, None]).tocsr()
        self.mean = np.asarray(normalized.mean(axis=0)).ravel()
        variance = np.asarray(normalized.power(2).mean(axis=0)).ravel() - self.mean**2
        biological_var = np.maximum(variance - self.mean * np.mean(1.0/depth_factor), 0)
        self.shape = np.clip(self.mean**2 / np.maximum(biological_var, 1e-8), 0.05, 1000)
        self.rate = self.shape / np.maximum(self.mean, 1e-8)
        self.rate[self.mean == 0] = 1e12
        self.proportions = self.mean / self.mean.sum()

    def generate(self, lfc, *, n_cells=400, rng):
        lfc = np.clip(np.nan_to_num(lfc, nan=0.0, posinf=8.0, neginf=-8.0), -8, 8)
        rows = rng.integers(0, self.controls.shape[0], n_cells)
        x = self.controls[rows].toarray().astype(float)
        depths = np.minimum(self.depths[rows], 1_000_000)
        depth_factor = self.depths[rows] / self.median_depth
        latent = rng.gamma(x + self.shape[None, :], 1.0 / (depth_factor[:, None] + self.rate[None, :]))
        latent[:, self.mean == 0] = 0
        desired = self.proportions * np.exp2(lfc)
        desired /= desired.sum()
        rates = latent * np.exp2(lfc)[None, :]
        rates /= rates.sum(axis=1, keepdims=True)
        # Fit only the sampled model's normalized mean to its prescribed mean.
        for _ in range(2):
            rates *= (desired / np.maximum(rates.mean(axis=0), 1e-15))[None, :]
            rates /= rates.sum(axis=1, keepdims=True)
        out = np.empty_like(x, dtype=np.int32)
        for i in range(n_cells):
            out[i] = rng.multinomial(int(depths[i]), rates[i])
        result = sp.csr_matrix(out)
        result.eliminate_zeros()
        return result
