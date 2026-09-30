"""Fast development diagnostics on perturbation-effect matrices.

PDS follows official panel exclusion and midrank ties on the supplied matrices.
Actual emitted-cell PDS can differ because normalization and sampling change those
matrices. NMAE here uses top profile deltas rather than real Wilcoxon-gated LFCs;
MSE uses split-half cross products rather than the official jackknife correction.
Aggregate board anchors are an approximation. None of the proxy sums is an
end-to-end six-metric score or a guarantee about a hidden context.
"""
from __future__ import annotations

import numpy as np

from vcc26.evalx.board import ANCHORS


def scale(member: str, raw: float) -> float:
    b, r = ANCHORS[member]
    s = (raw - b) / (r - b)
    return min(max(s, 0.0), 1.0) if member == 'mse' else s


def pds_raw(pred, real, *, exclude=None):
    """Official midrank cosine retrieval on the supplied effect matrices.

    ``exclude`` marks ALL panel-target genes, not one different gene per row.
    Zero-effect queries tie at 0.5, as in the official scorer. Without a mask,
    callers must already have removed every panel-target column.
    """
    from vcc26.bench import pds
    pred=np.asarray(pred,dtype=np.float64);real=np.asarray(real,dtype=np.float64)
    if pred.shape!=real.shape or pred.ndim!=2 or len(pred)<2:
        raise ValueError('PDS needs matching matrices with at least two targets')
    if not np.isfinite(pred).all() or not np.isfinite(real).all():
        raise ValueError('Effect matrices must be finite')
    mask=np.zeros(pred.shape[1],bool) if exclude is None else np.asarray(exclude,bool)
    if mask.shape!=(pred.shape[1],):raise ValueError('Incorrect exclusion mask')
    return pds(pred,real,mask)


def mse_raw(pred, truth_a, truth_b):
    """Split-half error-ratio diagnostic; NOT the official capped jackknife MSE.

    Cross products remove reference noise only under independent, zero-mean
    errors. Random cell halves can share guide and batch effects; nonlinear
    log profiles also have finite-sample bias. Do not infer a model-class bound.
    """
    num = float(np.einsum('pg,pg->p', pred - truth_a, pred - truth_b).mean())
    den = float(np.einsum('pg,pg->p', truth_a, truth_b).mean())
    return num / den if den > 0 else float('nan')


def nmae_raw(pred, truth, n_sig=120):
    """Development proxy on the largest log-profile deltas; NOT official NMAE.

    Official NMAE uses log2 fold changes and a real-side DE significance gate.
    Top absolute profile changes are not that gate. Never use this proxy to
    claim an official score or to rule out an architecture.
    """
    sig = np.argsort(-np.abs(truth), axis=1)[:, :n_sig]
    rows = np.arange(truth.shape[0])[:, None]
    p, t = pred[rows, sig], truth[rows, sig]
    return float(np.abs(p - t).sum() / max(np.abs(t).sum(), 1e-12))


def suite(pred, truth_a, truth_b, *, genes, targets, n_sig=120, weights=(1.0, 1.0, 1.0)):
    """Exact effect-matrix PDS plus explicitly approximate expression diagnostics.

    Scaling uses a regression to aggregated public board values; it is not the
    official context-wise normalization. ``sum`` is a development proxy only.
    """
    truth = (truth_a + truth_b) / 2.0
    if len(genes)!=np.asarray(pred).shape[1] or len(targets)!=len(pred):
        raise ValueError('Effect metadata dimensions differ')
    raw = {'pds': pds_raw(pred, truth, exclude=np.isin(genes,targets)), 'mse': mse_raw(pred, truth_a, truth_b),
           'nmae': nmae_raw(pred, truth, n_sig)}
    sc = {k: scale(k, v) for k, v in raw.items()}
    w = dict(zip(('pds', 'mse', 'nmae'), weights))
    sc['sum'] = sum(w[k] * sc[k] for k in ('pds', 'mse', 'nmae'))
    # Descriptive only: a mean cosine from one panel is not a universal threshold.
    N = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    C = N @ N.T
    sc['between'] = float(C[~np.eye(len(C), dtype=bool)].mean())
    return raw, sc
