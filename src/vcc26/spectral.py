"""Source-only spectral denoising of pooled perturbation profiles.

The basis uses public source perturbations, with evaluation target IDs excluded.
No held-out context responses enter fitting. Projection shrinks directions according
 to split-half reproducibility; sparse residuals can be retained separately.
"""
from dataclasses import dataclass
import numpy as np
import torch
from vcc26.atlas import profile, TS


def inverse_effect(p, delta):
    """Convert an additive log1p pseudobulk effect to compositional log2 ratios."""
    p = np.asarray(p, dtype=np.float64)
    q = np.expm1(np.maximum(np.log1p(TS * p)[None, :] + delta, 0.0)) / TS
    q /= np.maximum(q.sum(axis=1, keepdims=True), 1e-15)
    with np.errstate(divide='ignore', invalid='ignore'):
        out = np.log2(np.maximum(q, 1e-12) / np.maximum(p, 1e-12))
    out[:, p == 0] = 0
    return np.clip(out, -8, 8)


def half_effects(screen, targets, genes):
    counts = screen.halves(targets, genes)
    ctrl = screen.control_halves(genes)
    a = profile(counts[0]) - profile(ctrl[0])
    b = profile(counts[1]) - profile(ctrl[1])
    return a.astype(np.float32), b.astype(np.float32)


@dataclass
class SpectralModel:
    basis: np.ndarray
    reliability: np.ndarray
    train_targets: list

    @classmethod
    def fit(cls, screen, genes, *, exclude_targets=(), rank=256, max_targets=5000, seed=20260911):
        banned = set(exclude_targets) | {'non-targeting'}
        eligible = [t for t in screen.targets.target if t not in banned and screen.cells[t] >= 100
                    and min(screen.targets.loc[screen.row[t], ['cells_a','cells_b']]) >= 20]
        rng = np.random.default_rng(seed)
        chosen = sorted(rng.choice(eligible, min(max_targets,len(eligible)), replace=False).tolist())
        if len(chosen) < 10: raise ValueError('Insufficient source training targets')
        a, b = half_effects(screen, chosen, genes)
        # Remove each target's cis effect from basis fitting: the objective is trans response.
        from vcc26.challenge import axis
        index={g:i for i,g in enumerate(axis()[genes])}
        for i,t in enumerate(chosen):
            if t in index: a[i,index[t]]=b[i,index[t]]=0
        torch.manual_seed(seed)
        torch.set_float32_matmul_precision('high')
        torch.set_num_threads(8)
        full=torch.as_tensor((a+b)*.5,device='cuda')
        q=min(rank+16, len(chosen)-1, len(genes)-1)
        _, _, v=torch.svd_lowrank(full,q=q,niter=3)
        v=v[:,:rank]
        za=torch.as_tensor(a,device='cuda')@v
        zb=torch.as_tensor(b,device='cuda')@v
        signal=(za*zb).sum(0).clamp_min(0)
        energy=(((za+zb)*.5)**2).sum(0)
        reliability=(signal/energy.clamp_min(1e-12)).clamp(0,1)
        return cls(v.cpu().numpy(),reliability.cpu().numpy(),chosen)

    def predict(self, effects, rank=None, residual=0.0, reproducibility=True):
        k=self.basis.shape[1] if rank is None else rank
        v=self.basis[:,:k]
        z=np.asarray(effects,dtype=np.float32)@v
        if reproducibility: z*=self.reliability[:k]
        projected=z@v.T
        return projected+residual*(effects-projected)


def masked_mean(lfcs, present, measured, weights=None):
    """Average only sources measuring both this perturbation and this output gene."""
    w=np.ones(len(lfcs)) if weights is None else np.asarray(weights)
    numerator=np.zeros_like(lfcs[0],dtype=np.float64)
    denominator=np.zeros_like(numerator)
    for x,p,m,weight in zip(lfcs,present,measured,w):
        valid=np.asarray(p)[:,None]*np.asarray(m)[None,:]*weight
        numerator+=x*valid;denominator+=valid
    return numerator/np.maximum(denominator,1e-15)
