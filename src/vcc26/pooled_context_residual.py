"""Experimental low-rank context residual for pooled VCC effects.

This module is deliberately disconnected from the production/export pipeline.  It
fits a small bilinear ridge model in response-program space and always applies its
prediction as a norm-preserving, capped correction around an existing effect.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import torch


def unit_rows(x: np.ndarray, eps: float = 1e-8) -> tuple[np.ndarray, np.ndarray]:
    """Return row-unit vectors and their original norms."""
    x = np.asarray(x, dtype=np.float32)
    norm = np.linalg.norm(x, axis=1, keepdims=True)
    return np.divide(x, np.maximum(norm, eps), out=np.zeros_like(x), where=norm > eps), norm[:, 0]


def capped_update(anchor: np.ndarray, residual: np.ndarray, cap: float,
                  gate: np.ndarray | float = 1.0) -> np.ndarray:
    """Add a capped directional residual while preserving every anchor row norm."""
    if not 0 <= cap <= 1:
        raise ValueError("cap must be in [0, 1]")
    anchor = np.asarray(anchor, dtype=np.float32)
    residual = np.asarray(residual, dtype=np.float32)
    if anchor.shape != residual.shape:
        raise ValueError("anchor and residual must have the same shape")
    u, norm = unit_rows(anchor)
    rn = np.linalg.norm(residual, axis=1, keepdims=True)
    bounded = residual * np.minimum(1.0, cap / np.maximum(rn, 1e-8))
    g = np.asarray(gate, dtype=np.float32)
    if g.ndim == 1:
        g = g[:, None]
    candidate, _ = unit_rows(u + bounded * g)
    return candidate * norm[:, None]


def ensemble_snr(predictions: np.ndarray, eps: float = 1e-8) -> np.ndarray:
    """Reliability shrink for an ensemble of residuals, one gate per target."""
    predictions = np.asarray(predictions, dtype=np.float32)
    if predictions.ndim != 3 or predictions.shape[0] < 2:
        raise ValueError("predictions must have shape (members, rows, genes)")
    mean = predictions.mean(axis=0)
    signal = np.sum(mean * mean, axis=1)
    disagreement = np.mean(np.sum((predictions - mean[None, :]) ** 2, axis=2), axis=0)
    return np.clip(signal / (signal + disagreement + eps), 0.0, 1.0)


def ood_weight(score: np.ndarray, train_scores: np.ndarray, margin: float = 1.5,
               eps: float = 1e-8) -> float:
    """Return 1 inside the training control cloud and taper to 0 by ``margin`` times its radius."""
    if margin <= 1:
        raise ValueError("margin must be > 1")
    score = np.asarray(score, dtype=np.float64)
    train_scores = np.asarray(train_scores, dtype=np.float64)
    scale = np.std(train_scores, axis=0, ddof=0)
    keep = scale > eps
    if not keep.any():
        return 0.0
    center = train_scores.mean(axis=0)
    train_d = np.linalg.norm((train_scores[:, keep] - center[keep]) / scale[keep], axis=1)
    radius = max(float(np.max(train_d)), eps)
    distance = float(np.linalg.norm((score[keep] - center[keep]) / scale[keep]))
    return float(np.clip((margin * radius - distance) / ((margin - 1) * radius), 0.0, 1.0))


def _svd_basis(x: torch.Tensor, rank: int) -> tuple[torch.Tensor, torch.Tensor]:
    mean = x.mean(0, keepdim=True)
    q = min(rank, x.shape[0] - 1, x.shape[1])
    if q < 1:
        raise ValueError("not enough observations for a low-rank basis")
    _, _, basis = torch.pca_lowrank(x - mean, q=q, center=False, niter=4)
    return mean, basis


def _features(anchor_scores: torch.Tensor, context_scores: torch.Tensor,
              interaction: bool) -> torch.Tensor:
    ones = torch.ones((len(anchor_scores), 1), device=anchor_scores.device, dtype=anchor_scores.dtype)
    if not interaction:
        return torch.cat((ones, anchor_scores), dim=1)
    cross = (anchor_scores[:, :, None] * context_scores[:, None, :]).flatten(1)
    return torch.cat((ones, anchor_scores, context_scores, cross), dim=1)


def _ridge(x: torch.Tensor, y: torch.Tensor, penalty: float) -> torch.Tensor:
    eye = torch.eye(x.shape[1], device=x.device, dtype=x.dtype)
    eye[0, 0] = 0.0
    return torch.linalg.solve(x.T @ x + penalty * eye, x.T @ y)


@dataclass
class LowRankContextResidual:
    """GPU-fitted response-program residual with a context-blind control model."""

    anchor_mean: np.ndarray
    anchor_basis: np.ndarray
    residual_mean: np.ndarray
    residual_basis: np.ndarray
    control_mean: np.ndarray
    control_basis: np.ndarray
    train_context_scores: np.ndarray
    contextual_weights: list[np.ndarray]
    blind_weights: list[np.ndarray]

    @classmethod
    def fit(cls, anchors: np.ndarray, residuals: np.ndarray, controls: np.ndarray,
            context_ids: np.ndarray, *, anchor_rank: int = 24, residual_rank: int = 24,
            context_rank: int = 4, penalty: float = 0.1, members: int = 3,
            seed: int = 20261004, device: str | None = None) -> "LowRankContextResidual":
        dev = torch.device(device or ("cuda" if torch.cuda.is_available() else "cpu"))
        a = torch.as_tensor(np.asarray(anchors, np.float32), device=dev)
        r = torch.as_tensor(np.asarray(residuals, np.float32), device=dev)
        c = torch.as_tensor(np.asarray(controls, np.float32), device=dev)
        ids = np.asarray(context_ids, dtype=np.int64)
        if len(a) != len(r) or len(a) != len(ids) or c.shape[0] <= ids.max(initial=-1):
            raise ValueError("inconsistent training arrays")
        torch.manual_seed(seed)
        am, av = _svd_basis(a, anchor_rank)
        rm, rv = _svd_basis(r, residual_rank)
        cm, cv = _svd_basis(c, context_rank)
        az = (a - am) @ av
        rz = (r - rm) @ rv
        cz_all = (c - cm) @ cv
        cz = cz_all[torch.as_tensor(ids, device=dev)]
        contextual, blind = [], []
        rng = np.random.default_rng(seed)
        unique = np.unique(ids)
        for _ in range(members):
            chosen = rng.choice(unique, size=len(unique), replace=True)
            rows = np.concatenate([np.flatnonzero(ids == j) for j in chosen])
            # A small row bootstrap makes the ensemble reflect target as well as context uncertainty.
            rows = rng.choice(rows, size=len(rows), replace=True)
            ix = torch.as_tensor(rows, device=dev)
            contextual.append(_ridge(_features(az[ix], cz[ix], True), rz[ix], penalty).cpu().numpy())
            blind.append(_ridge(_features(az[ix], cz[ix], False), rz[ix], penalty).cpu().numpy())
        return cls(am.cpu().numpy()[0], av.cpu().numpy(), rm.cpu().numpy()[0], rv.cpu().numpy(),
                   cm.cpu().numpy()[0], cv.cpu().numpy(), cz_all.cpu().numpy(), contextual, blind)

    def context_score(self, control: np.ndarray) -> np.ndarray:
        return (np.asarray(control, np.float32) - self.control_mean) @ self.control_basis

    def predict(self, anchors: np.ndarray, control: np.ndarray, *, interaction: bool = True,
                device: str | None = None) -> tuple[np.ndarray, np.ndarray, float]:
        dev = torch.device(device or ("cuda" if torch.cuda.is_available() else "cpu"))
        a = torch.as_tensor(np.asarray(anchors, np.float32), device=dev)
        az = (a - torch.as_tensor(self.anchor_mean, device=dev)) @ torch.as_tensor(self.anchor_basis, device=dev)
        cs = self.context_score(control)
        cz = torch.as_tensor(np.broadcast_to(cs, (len(a), len(cs))).copy(), device=dev)
        x = _features(az, cz, interaction)
        weights = self.contextual_weights if interaction else self.blind_weights
        rv = torch.as_tensor(self.residual_basis, device=dev)
        rm = torch.as_tensor(self.residual_mean, device=dev)
        predictions = []
        for w in weights:
            z = x @ torch.as_tensor(w, device=dev)
            predictions.append((rm + z @ rv.T).cpu().numpy())
        stack = np.stack(predictions)
        return stack.mean(0), ensemble_snr(stack), ood_weight(cs, self.train_context_scores)
