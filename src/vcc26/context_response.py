"""Control-covariance response transport under a shared exponential-tilt model.

Linear response gives delta_mean = Cov(control) @ intervention_force. We estimate
forces in a shared low-dimensional gene space in source contexts, then apply the
target control covariance. Counting-noise covariance is subtracted before transport.
No target-context perturbed cells enter fitting or prediction.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import torch
from vcc26.atlas import TS,realize,Screen
from vcc26 import challenge
from vcc26.spectral import inverse_effect
from vcc26.provenance import complete,file_identity,source_identity

ROOT=DATA_ROOT/'campaign/20260911/context_response'

def cell_features(counts,p):
    counts=sp.csr_matrix(counts);depth=np.asarray(counts.sum(1)).ravel().astype(float)
    if np.any(depth<=0):raise ValueError('Empty cells')
    jac=TS/(1+TS*p)
    x=counts.toarray().astype(np.float32);x/=depth[:,None];x-=p;x*=jac
    return x,depth,jac


def covariance(counts,p,basis):
    x,depth,jac=cell_features(counts,p);z=x@basis;z-=z.mean(0)
    empirical=z.T@z/(len(z)-1);invdepth=np.mean(1/depth)
    jp=jac*p;projected=jp@basis
    noise=(basis.T@((jac*jac*p)[:,None]*basis)-np.outer(projected,projected))*invdepth
    bio=(empirical-noise);bio=(bio+bio.T)*.5
    values,vectors=np.linalg.eigh(bio)
    return (vectors*np.maximum(values,0))@vectors.T


def fit(rank=64,n_cells=3000):
    ROOT.mkdir(parents=True,exist_ok=True);names=['replogle_k562_gwps','orion_hct116'];screens={s:Screen.load(s) for s in names}
    genes=challenge.axis();g=np.arange(len(genes));ps={s:sc.control_proportions(g) for s,sc in screens.items()}
    common=np.logical_and.reduce([sc.measured & (ps[s]>5e-6) for s,sc in screens.items()]);idx=np.flatnonzero(common)
    matrices={};samples={}
    for name in names:
        controls=sp.load_npz(DATA_ROOT/f'atlas/{name}/controls.npz')
        rows=np.random.default_rng(77).choice(len(controls.indptr)-1,min(n_cells,controls.shape[0]),replace=False)
        samples[name]=controls[rows]
        x,_,_=cell_features(samples[name],ps[name]);x=x[:,idx];x-=x.mean(0);matrices[name]=x
    x=torch.as_tensor(np.concatenate(list(matrices.values())),device='cuda');torch.manual_seed(77)
    _,_,v=torch.svd_lowrank(x,q=rank+8,niter=3)
    basis=np.zeros((len(genes),rank),np.float32);basis[idx]=v[:,:rank].cpu().numpy()
    saved=dict(basis=basis,genes=genes.astype(str),sources=np.asarray(names))
    for name in names:
        saved[name+'_p']=ps[name];saved[name+'_cov']=covariance(samples[name],ps[name],basis)
    path=ROOT/'model.npz';np.savez(path,**saved)
    complete(ROOT/'complete.json',dict(code=file_identity(__file__),controls=[file_identity(DATA_ROOT/f'atlas/{s}/controls.npz') for s in names],rank=rank,cells=n_cells,seed=77),[path])
    print('MODEL',path,'rank',rank,'genes',len(idx),flush=True)
    return path


class ContextResponse:
    def __init__(self,counts,*,ridge=.1,rank=64):
        with np.load(ROOT/'model.npz') as f:self.model={k:f[k] for k in f.files}
        self.basis=self.model['basis'][:,:rank];self.ridge=ridge
        counts=sp.csr_matrix(counts);p=np.asarray(counts.sum(0)).ravel().astype(float);p/=p.sum();self.p=p
        rows=np.random.default_rng(991).choice(counts.shape[0],min(3000,counts.shape[0]),replace=False)
        self.target_cov=covariance(counts[rows],p,self.basis)

    def transform(self,lfc,strength=.25):
        forces=[];k=self.basis.shape[1]
        for name in self.model['sources']:
            p=self.model[str(name)+'_p'];cov=self.model[str(name)+'_cov'][:k,:k]
            z=realize(p,lfc)@self.basis
            stabilizer=self.ridge*np.trace(cov)/k+1e-6
            forces.append(np.linalg.solve(cov+stabilizer*np.eye(k),z.T).T)
        force=np.mean(forces,axis=0);transport=force@self.target_cov
        delta=realize(self.p,lfc);baseline=delta@self.basis
        corrected=delta+strength*(transport-baseline)@self.basis.T
        return inverse_effect(self.p,corrected)
