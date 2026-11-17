"""Visible-control-conditioned programs in pooled log-expression coordinates.

Rows receive equal weight. Unknown effects are neutral only when completing the
full compositional denominator, and are masked during program fitting. This is a
modeling assumption, not an estimate of the unknown effects. No response from the
visible context is used. The pooled profile is depth weighted by definition.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import tempfile

import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch

from vcc26.backbone.library import CONTEXTS, assert_held_out
from vcc26.deep.sources import select_dense_screen
from vcc26.provenance import atomic_json, cache_valid, complete, digest, file_identity

BULK_DEPTH = 50000.0
CLIP = 3.0


def lfc_to_delta(lfc, proportions):
    """Normalize across the entire visible axis, including unknown background."""
    p = np.asarray(proportions, dtype=np.float64)
    values = np.clip(np.asarray(lfc, dtype=np.float64), -CLIP, CLIP)
    if not np.isfinite(values).all():
        raise ValueError('Effects must be finite after explicit missing-value handling')
    q = p * np.exp2(values)
    q /= q.sum(axis=-1, keepdims=True)
    return np.log1p(BULK_DEPTH * q) - np.log1p(BULK_DEPTH * p)


def delta_to_proportions(delta, proportions):
    """Project inverse-log profiles onto nonnegative, normalized compositions.

    A PCA reconstruction can imply negative expression. Clamp these coordinates
    to zero, retain technical zeros, then renormalize; this alters the projection.
    """
    p = np.asarray(proportions, dtype=np.float64)
    value = np.asarray(delta, dtype=np.float64) + np.log1p(BULK_DEPTH * p)
    if not np.isfinite(value).all():
        raise ValueError('Nonfinite reconstructed profile')
    # A normalized proportion cannot exceed one; this also prevents exp overflow.
    q = np.expm1(np.clip(value, 0.0, np.log1p(BULK_DEPTH))) / BULK_DEPTH
    q[..., p == 0] = 0
    total = q.sum(axis=-1, keepdims=True)
    if np.any(total <= 0):
        raise ValueError('Reconstructed profile has no positive mass')
    return q / total


def _controls(path):
    a = ad.read_h5ad(path)
    if 'target_gene' not in a.obs or not (a.obs.target_gene.astype(str) == 'non-targeting').all():
        raise ValueError('Program fitting requires exclusively visible non-targeting controls')
    if 'context' not in a.obs or a.obs['context'].isna().any() or a.obs['context'].nunique() != 1:
        raise ValueError('Visible controls must identify exactly one context')
    if not a.var_names.is_unique or not a.obs_names.is_unique:
        raise ValueError('Control gene and cell identifiers must be unique')
    x = sp.csr_matrix(a.X, dtype=np.float64)
    if not np.isfinite(x.data).all() or np.any(x.data < 0) or np.any(x.data != np.floor(x.data)):
        raise ValueError('Visible controls must contain finite nonnegative integer counts')
    depths = np.asarray(x.sum(axis=1)).ravel()
    if not len(depths) or np.any(depths <= 0):
        raise ValueError('Visible controls must have positive cell depths')
    p = np.asarray(x.sum(axis=0)).ravel() / depths.sum()
    mean_cpm = np.asarray(x.multiply(1e6 / depths[:, None]).mean(axis=0)).ravel()
    return a.var_names.to_numpy().astype(str), p, mean_cpm, str(a.obs['context'].iloc[0])


def _screen_deltas(raw, targets, source_genes, genes, proportions, union):
    """Remove cis effects before normalization, and mask absent PCA coordinates."""
    index = {gene: i for i, gene in enumerate(genes)}
    source = np.array([i for i, gene in enumerate(source_genes) if gene in index], dtype=int)
    destination = np.array([index[source_genes[i]] for i in source], dtype=int)
    result = np.empty((len(targets), len(union)), dtype=np.float32)
    for start in range(0, len(targets), 256):
        stop = min(start + 256, len(targets))
        measured = np.zeros((stop - start, len(genes)), dtype=bool)
        effect = np.zeros(measured.shape, dtype=np.float64)
        values = np.asarray(raw[start:stop, source], dtype=np.float64)
        measured[:, destination] = np.isfinite(values)
        effect[:, destination] = np.clip(np.where(np.isfinite(values), values, 0.0), -CLIP, CLIP)
        for row, target in enumerate(targets[start:stop]):
            if target in index:
                effect[row, index[target]] = 0
                measured[row, index[target]] = False
        delta = lfc_to_delta(effect, proportions)[:, union]
        delta[~measured[:, union]] = np.nan
        result[start:stop] = delta
    return result


def _fit_basis(rows, rank, seed, device):
    count = np.isfinite(rows).sum(axis=0)
    mean = np.divide(np.nansum(rows, axis=0), count, out=np.zeros(rows.shape[1]), where=count > 0)
    missing = ~np.isfinite(rows)
    centered = np.where(missing, 0.0, rows - mean).astype(np.float32)
    if rank < 1 or rank > min(centered.shape):
        raise ValueError(f'Rank {rank} exceeds source matrix dimensions {centered.shape}')
    if device == 'cuda' and not torch.cuda.is_available():
        raise RuntimeError('Bulk program fitting requires CUDA')
    torch.manual_seed(seed)
    x = torch.as_tensor(centered, device=device)
    mask = torch.as_tensor(missing, device=device)
    q = min(rank + 16, min(x.shape))
    # Fixed source-only completion; neither rank nor iteration count sees outcomes.
    with torch.no_grad():
        for iteration in range(3):
            _, singular, vectors = torch.pca_lowrank(x, q=q, center=False, niter=4)
            basis = vectors[:, :rank]
            if iteration < 2:
                for start in range(0, len(x), 256):
                    part = x[start:start + 256]
                    reconstruction = (part @ basis) @ basis.T
                    local_mask = mask[start:start + 256]
                    part[local_mask] = reconstruction[local_mask]
    return mean.astype(np.float32), basis.cpu().numpy(), singular.cpu().numpy()


def fit(controls, corpora, work, rank=128, *, seed=43, sig_dir=None, device='cuda'):
    """Fit immutable source-only programs conditioned on one visible control set."""
    controls, work = Path(controls), Path(work)
    corpora = list(corpora)
    if not corpora or len(set(corpora)) != len(corpora):
        raise ValueError('Choose distinct source corpora')
    control_identity = file_identity(controls)
    genes, p, mean_cpm, context = _controls(controls)
    assert_held_out(corpora, context)
    roots = [select_dense_screen(c, work, sig_dir=sig_dir) for c in corpora]
    axes = []
    for root in roots:
        with np.load(root / 'axes.npz') as a:
            axes.append({k: a[k].astype(str) for k in ['genes', 'targets']})
    measured_genes = set(np.concatenate([a['genes'] for a in axes]))
    union = np.array([i for i, gene in enumerate(genes) if gene in measured_genes], dtype=np.int64)
    if not len(union):
        raise ValueError('No measured source genes overlap the visible axis')
    identity = {
        'controls': control_identity, 'context': context, 'gene_axis_sha256': digest(genes.tolist()),
        'corpora': corpora, 'corpus_contexts': {c: CONTEXTS[c] for c in corpora},
        'sources': [file_identity(r / 'complete.json') for r in roots],
        'code': file_identity(__file__), 'selector_code': file_identity(Path(__file__).with_name('sources.py')),
        'rank': rank, 'seed': seed, 'device': device, 'clip': CLIP, 'bulk_depth': BULK_DEPTH,
        'completion_iterations': 2, 'weighting': 'equal source target rows',
        'cis': 'neutralize before normalization; mask in PCA; restore base multiplier after inversion',
        'missing': 'neutral for normalization; masked for PCA',
    }
    root = work / 'bulk_programs' / digest(identity)[:20]
    if cache_valid(root / 'complete.json', identity):
        return root
    if root.exists():
        raise FileExistsError(f'Refusing to overwrite incomplete or changed model artifact: {root}')
    blocks = []
    for source, axis in zip(roots, axes):
        raw = np.load(source / 'lfc.npy', mmap_mode='r')
        if raw.shape != (len(axis['targets']), len(axis['genes'])):
            raise ValueError('Source matrix dimensions disagree with its axes')
        blocks.append(_screen_deltas(raw, axis['targets'], axis['genes'], genes, p, union))
    rows = np.concatenate(blocks)
    del blocks
    print(f'[bulk programs] fitting rank {rank} to {rows.shape} in {context} on {device}', flush=True)
    mean, basis, singular = _fit_basis(rows, rank, seed, device)
    if file_identity(controls) != control_identity:
        raise RuntimeError('Visible controls changed during fitting')
    parent = root.parent
    parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.bulk-', dir=parent) as temporary:
        stage = Path(temporary) / 'artifact'
        stage.mkdir()
        np.savez(stage / 'model.npz', genes=genes, proportions=p, mean_cpm=mean_cpm,
                 union=union, mean=mean, basis=basis, singular_values=singular)
        atomic_json(stage / 'metadata.json', {'identity': identity, 'corpora': corpora,
                    'context': context, 'corpus_contexts': identity['corpus_contexts'],
                    'controls': control_identity, 'gene_axis_sha256': identity['gene_axis_sha256']})
        stage.rename(root)
    complete(root / 'complete.json', identity, [root / 'model.npz', root / 'metadata.json'])
    return root


class BulkProgramLibrary:
    """Denoise trans effects in the control-bound pooled-expression geometry.

    Cis is excluded from the projection input and reconstruction; its clipped base
    multiplier is reapplied before final normalization. This keeps its meaning as
    a relative effect rather than fixing a target's absolute compositional mass.
    All unmodeled genes keep their base-transformed coordinates during inversion.
    """
    def __init__(self, base, model, *, rank=64, residual=0.5, controls=None):
        self.base, self.root = base, Path(model)
        meta = json.loads((self.root / 'metadata.json').read_text())
        if not cache_valid(self.root / 'complete.json', meta['identity']):
            raise ValueError('Incomplete or changed bulk program model')
        bound_controls = controls if controls is not None else meta['controls']['path']
        if file_identity(bound_controls) != meta['controls']:
            raise ValueError('Visible controls do not match the fitted context binding')
        self.corpora, self.context = meta['corpora'], meta['context']
        assert_held_out(self.corpora, self.context)
        if not 0 <= residual <= 1:
            raise ValueError('Residual must be in [0,1]')
        with np.load(self.root / 'model.npz') as a:
            self.genes = a['genes']; self.proportions = a['proportions']; self.mean_cpm = a['mean_cpm']
            self.union = a['union']; self.mean = a['mean']; full_basis = a['basis']
        if digest(self.genes.tolist()) != meta['gene_axis_sha256']:
            raise ValueError('Model gene axis disagrees with its context binding')
        if rank < 1 or rank > full_basis.shape[1]:
            raise ValueError('Requested rank is outside the fitted program rank')
        self.basis, self.residual = full_basis[:, :rank], residual
        self.index = {gene: i for i, gene in enumerate(self.genes)}

    def predict(self, target, genes, ctrl_cpm, **kwargs):
        if not np.array_equal(np.asarray(genes, dtype=str), self.genes):
            raise ValueError('Prediction gene axis differs from the fitted visible controls')
        cpm = np.asarray(ctrl_cpm, dtype=np.float64)
        if cpm.shape != self.mean_cpm.shape or not np.allclose(cpm, self.mean_cpm, rtol=1e-5, atol=1e-6):
            raise ValueError('Prediction controls differ from the fitted visible controls')
        shrink = kwargs.pop('shrink', 0.9)
        raw = np.asarray(self.base.predict(target, self.genes, self.mean_cpm, shrink=1.0,
                         require_significance=False, max_genes=0, cpm_gate=0.0), dtype=np.float64)
        raw = np.clip(raw, -CLIP, CLIP)
        cis_index = self.index.get(target)
        cis = raw[cis_index] if cis_index is not None else 0.0
        neutral = raw.copy()
        if cis_index is not None:
            neutral[cis_index] = 0.0
        delta = lfc_to_delta(neutral, self.proportions)
        centered = delta[self.union] - self.mean
        cis_feature = np.flatnonzero(self.union == cis_index) if cis_index is not None else np.array([], dtype=int)
        centered[cis_feature] = 0.0
        projected = (centered @ self.basis) @ self.basis.T + self.mean
        mixed = delta.copy()
        mixed[self.union] = self.residual * delta[self.union] + (1 - self.residual) * projected
        if cis_index is not None:
            mixed[cis_index] = delta[cis_index]
        q = delta_to_proportions(mixed, self.proportions)
        if cis_index is not None:
            q[cis_index] *= np.exp2(cis)
        q /= q.sum()
        result = np.zeros(len(q), dtype=np.float64)
        positive = self.proportions > 0
        # Finite floor prevents a zero PCA reconstruction from producing -inf LFC.
        result[positive] = np.log2(np.maximum(q[positive] / self.proportions[positive], 2.0 ** -32))
        return shrink * result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--controls', required=True, type=Path)
    parser.add_argument('--corpora', default='replogle_k562_gwps,xatlas_hct116')
    parser.add_argument('--work', required=True, type=Path)
    parser.add_argument('--rank', default=128, type=int)
    args = parser.parse_args()
    print(fit(args.controls, args.corpora.split(','), args.work, args.rank), flush=True)
