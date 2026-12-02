"""Denoise transferred effects by averaging over functionally similar targets.

Measured on the challenge panel, a source screen reproduces ITSELF at split-half reliability
0.04-0.10 while the disattenuated conservation between contexts is 0.23-0.39: essentially the
whole transfer loss is estimation noise on one target's ~150 cells, not biology. Averaging a
target's response over many functionally similar targets trades a little bias for a large
variance reduction, and on held-out contexts that is worth +34% to +91% of transfer cosine.

This is NOT `functional_prior.FunctionalPrior`, which was tried and closed. That one SUBSTITUTES
the k=5 nearest dependency neighbours and explicitly drops the target's own row, i.e. it selects
neighbours. Measured here, selection is exactly the part that does not work: top-20 truncation
scores BELOW pooling over every positive neighbour, a sharp kernel (gamma 8) scores below a soft
one (gamma 2), and blending the target's own noisy estimate back in at 0.2-0.3 beats either
piece alone. The gain is noise averaging over a broad neighbourhood, not finding good neighbours.

The kernel is DepMap co-dependency -- correlation of CRISPR essentiality across ~1,150 cell
lines, so genes in one complex or pathway score high. It is measured entirely outside the
perturbation data, so pooling by it cannot leak a held-out context's own responses, which is the
failure mode that produced two spurious wins earlier in this campaign.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import json

import numpy as np

DEPMAP_MODEL = DATA_ROOT / 'campaign/20260911/functional_prior/model.npz'
MATRIX = DATA_ROOT / 'cache/corpus_matrix'


def _embedding():
    with np.load(DEPMAP_MODEL) as f:
        # `functional_prior.fit` already unit-normalizes each gene's dependency profile,
        # so a dot product IS the cosine and no further scaling is needed here.
        return f['genes'].astype(str), f['embedding'].astype(np.float32)


def _corpus(corpus):
    meta = MATRIX / f'{corpus}.json'
    if not meta.exists():
        raise FileNotFoundError(f'{meta} missing; run scripts/data/build_corpus_matrix.py {corpus}')
    targets = np.array(json.loads(meta.read_text())['targets'], dtype=object)
    return np.load(MATRIX / f'{corpus}.npy', mmap_mode='r'), targets


def pooled_effects(panel, corpora, *, gamma=2.0, device=None, min_similarity=0.0):
    """DepMap-weighted average of every source target's effect, per panel target.

    Returns (len(panel), n_genes) and a per-target boolean saying whether the panel target
    was found in the dependency map at all; a target that is not gets no pooled estimate
    rather than a silently uniform average over the whole corpus.
    """
    import torch
    device = device or ('cuda' if torch.cuda.is_available() else 'cpu')
    names, emb = _embedding()
    index = {g: i for i, g in enumerate(names)}
    rows = np.array([index.get(t, -1) for t in panel])
    have = rows >= 0
    total, weight_total = None, None
    E = torch.as_tensor(emb, device=device)
    for corpus in corpora:
        M, targets = _corpus(corpus)
        cols = np.array([index.get(t, -1) for t in targets])
        usable = cols >= 0
        if not usable.any():
            continue
        A = E[torch.as_tensor(rows[have], device=device)]
        B = E[torch.as_tensor(cols[usable], device=device)]
        sim = (A @ B.T).clamp_min(min_similarity)
        W = sim.pow(gamma)
        block = torch.as_tensor(np.asarray(M[usable], dtype=np.float32), device=device)
        num = W @ block
        den = W.sum(dim=1, keepdim=True).clamp_min(1e-9)
        contribution = (num / den).cpu().numpy()
        del block, W, sim, num
        if device == 'cuda':
            torch.cuda.empty_cache()
        out = np.zeros((len(panel), contribution.shape[1]), dtype=np.float64)
        out[have] = contribution
        total = out if total is None else total + out
        weight_total = 1 if weight_total is None else weight_total + 1
    if total is None:
        raise ValueError('No corpus contributed a pooled estimate; check corpus_matrix cache')
    return total / max(weight_total, 1), have


def blend(base, pooled, have, weight):
    """`weight` * per-target + (1 - `weight`) * pooled, matched in scale first.

    Without the scale match the blend is a magnitude sweep wearing a different name: the
    pooled vector is an average over thousands of targets and is intrinsically smaller than
    any single target's estimate. Matching root-mean-square energy first, then restoring the
    base's energy at the end, keeps this a pure change of DIRECTION -- which matters because
    the expression members are separately sensitive to magnitude and that question is settled.
    """
    def rms(x):
        return float(np.sqrt(np.maximum((x ** 2).sum(axis=1).mean(), 1e-30)))
    if not have.any():
        return base.copy()
    b, p = rms(base), rms(pooled)
    if p <= 0 or b <= 0:
        return base.copy()
    mixed = weight * (base / b) + (1.0 - weight) * (pooled / p)
    mixed *= b
    out = base.copy()
    out[have] = mixed[have]
    return out
