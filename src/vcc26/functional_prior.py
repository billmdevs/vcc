"""Borrow trans effects from genes with similar public DepMap dependency profiles."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import numpy as np,pandas as pd,torch
from vcc26.provenance import complete,file_identity
from vcc26.backbone.library import TransferLibrary
from vcc26 import challenge
ROOT=DATA_ROOT/'campaign/20260911/functional_prior'

def fit():
    ROOT.mkdir(parents=True,exist_ok=True);source=DATA_ROOT/'raw/depmap/CRISPRGeneEffect.csv'
    frame=pd.read_csv(source,index_col=0);genes=np.array([x.split(' (')[0] for x in frame.columns]);x=frame.to_numpy(dtype=np.float32).T
    if len(set(genes))!=len(genes):raise ValueError('Duplicated dependency gene names')
    mean=np.nanmean(x,axis=1,keepdims=True);x=np.where(np.isfinite(x),x,mean);x=np.clip(x,-3,1)
    x-=x.mean(1,keepdims=True);std=x.std(1);x/=np.maximum(np.linalg.norm(x,axis=1,keepdims=True),1e-12)
    np.savez(ROOT/'model.npz',genes=genes,embedding=x,std=std)
    complete(ROOT/'complete.json',dict(source=file_identity(source),code=file_identity(__file__),winsor=[-3,1]),[ROOT/'model.npz'])
    print('FITTED dependency profiles',x.shape,flush=True)

class FunctionalPrior:
    def __init__(self,corpora,held_out=None,k=5,threshold=.35):
        with np.load(ROOT/'model.npz') as f:self.genes=f['genes'];self.x=f['embedding'];self.std=f['std']
        self.index={g:i for i,g in enumerate(self.genes)};self.corpora=corpora;self.held=held_out;self.k=k;self.threshold=threshold

    def predict(self,targets,target_p):
        from vcc26.atlas import Screen
        registry={'replogle_k562_gwps':'replogle_k562_gwps','xatlas_hct116':'orion_hct116'}
        eligible=set()
        for c in self.corpora:
            s=Screen.load(registry[c]);eligible.update(s.cells[s.cells>=200].index)
        allowed=np.array([g in eligible for g in self.genes]) & (self.std>.02)
        rows=np.array([self.index.get(t,-1) for t in targets]);valid=rows>=0
        sim=np.full((len(targets),len(self.genes)),-1.,np.float32)
        torch.set_num_threads(4)
        with torch.no_grad():
            sim[valid]=(torch.as_tensor(self.x[rows[valid]],device='cuda')@torch.as_tensor(self.x,device='cuda').T).cpu().numpy()
        sim[:,~allowed]=-1
        sim[np.flatnonzero(valid),rows[valid]]=-1
        neighbors=np.argsort(-sim,axis=1)[:,:self.k]
        names=sorted(set(self.genes[j] for i,js in enumerate(neighbors) for j in js if sim[i,j]>=self.threshold))
        library=TransferLibrary(self.corpora,names,DATA_ROOT/'signatures',held_out=self.held)
        genes=challenge.axis();idx={g:i for i,g in enumerate(genes)};lfcs={}
        for t in names:
            lfc=library.predict(t,genes,target_p*1e6,shrink=1.,require_significance=False,max_genes=0)
            # Another gene's direct knockdown is not a transferable trans effect.
            if t in idx:lfc[idx[t]]=0
            lfcs[t]=lfc
        out=np.zeros((len(targets),len(genes)));support=np.zeros(len(targets))
        for i,js in enumerate(neighbors):
            weights=[];values=[]
            for j in js:
                if sim[i,j]<self.threshold:continue
                t=self.genes[j]
                if t not in library.by_target:continue
                weights.append(float(sim[i,j])**4);values.append(lfcs[t])
            if weights:
                out[i]=np.average(values,axis=0,weights=weights);support[i]=max(sim[i,js])
        return out,support
