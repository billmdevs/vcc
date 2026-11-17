"""GPU gamma-Poisson sampling with explicit independent per-target RNGs.

Poisson emission adds ordinary count sampling; it does not optimize any scorer
statistic. A pooled-mean option tests whether depth weighting matters for transfer.
"""
from __future__ import annotations
import numpy as np
import scipy.sparse as sp
import torch
from vcc26.engine.calibrated import CalibratedGenerator


class GPUGenerator(CalibratedGenerator):
    def __init__(self,controls,*,pooled=False,iterations=2):
        super().__init__(controls)
        if not torch.cuda.is_available():raise RuntimeError('GPU generator requires CUDA')
        self.device='cuda';self.pooled=pooled;self.iterations=iterations
        self.tshape=torch.as_tensor(self.shape,dtype=torch.float32,device='cuda')
        self.trate=torch.as_tensor(self.rate,dtype=torch.float32,device='cuda')
        self.tzero=torch.as_tensor(self.mean==0,device='cuda')
        proportions=np.asarray(self.controls.sum(axis=0)).ravel()/self.depths.sum() if pooled else self.proportions
        self.tproportions=torch.as_tensor(proportions,dtype=torch.float32,device='cuda')

    @torch.no_grad()
    def generate(self,lfc,*,n_cells=400,rng):
        rows=rng.integers(0,self.controls.shape[0],n_cells)
        seed=int(rng.integers(0,2**63-1));gen=torch.Generator(device='cuda').manual_seed(seed)
        x=torch.as_tensor(self.controls[rows].toarray(),dtype=torch.float32,device='cuda')
        depth=torch.as_tensor(np.minimum(self.depths[rows],990000),dtype=torch.float32,device='cuda')
        factor=torch.as_tensor(self.depths[rows]/self.median_depth,dtype=torch.float32,device='cuda')
        latent=torch._standard_gamma(x+self.tshape,generator=gen)/(factor[:,None]+self.trate)
        latent[:,self.tzero]=0
        change=torch.exp2(torch.as_tensor(np.clip(np.nan_to_num(lfc),-8,8),dtype=torch.float32,device='cuda'))
        desired=self.tproportions*change;desired/=desired.sum()
        rates=latent*change;rates/=rates.sum(dim=1,keepdim=True)
        for _ in range(self.iterations):
            current=(rates*depth[:,None]).sum(dim=0)/depth.sum() if self.pooled else rates.mean(dim=0)
            rates*=desired/torch.clamp(current,min=1e-15)
            rates/=rates.sum(dim=1,keepdim=True)
        out=torch.poisson(rates*depth[:,None],generator=gen).to(torch.int32).cpu().numpy()
        if np.max(out.sum(axis=1))>1000000:raise ValueError('Generated cell exceeds count limit')
        result=sp.csr_matrix(out);result.eliminate_zeros();return result
