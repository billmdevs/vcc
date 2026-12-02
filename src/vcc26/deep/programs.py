"""Learn response programs from public reference screens, on the GPU.

No validation-context responses enter fitting. Target-gene (cis) effects are
removed before learning so knockdown diagonals cannot dominate the programs.
Missing measurements are explicitly masked; they are not learned as zeros.
"""
from __future__ import annotations
from vcc26.paths import DATA_ROOT
import argparse,gc,json,time
from pathlib import Path
import numpy as np
import polars as pl
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import torch
from vcc26.provenance import atomic_json,cache_valid,complete,digest,file_identity
from vcc26.backbone.library import assert_held_out

DATA=DATA_ROOT


def dense_screen(corpus,work):
    source=DATA/'signatures'/f'{corpus}.de.parquet'
    identity={'source':file_identity(source),'code':file_identity(__file__)['sha256']}
    root=Path(work)/'matrices'/(corpus+'-'+digest(identity)[:12]);root.mkdir(parents=True,exist_ok=True)
    if cache_valid(root/'complete.json',identity):
        return root
    print(f'[{corpus}] indexing measured responses',flush=True)
    scan=pl.scan_parquet(source)
    targets=scan.select('target').unique().sort('target').collect()['target'].to_numpy().astype(str)
    genes=scan.select('gene').unique().sort('gene').collect()['gene'].to_numpy().astype(str)
    x=np.lib.format.open_memmap(root/'lfc.npy',mode='w+',dtype='float32',shape=(len(targets),len(genes)))
    x[:]=np.nan
    target_axis=pa.array(targets);gene_axis=pa.array(genes)
    for batch in pq.ParquetFile(source).iter_batches(batch_size=1000000,columns=['target','gene','log2_fold_change']):
        t=pc.index_in(batch.column(0),value_set=target_axis).to_numpy()
        g=pc.index_in(batch.column(1),value_set=gene_axis).to_numpy()
        value=batch.column(2).to_numpy().astype(np.float32)
        value[~np.isfinite(value)]=np.nan
        x[t,g]=value
    x.flush();np.savez(root/'axes.npz',targets=targets,genes=genes)
    complete(root/'complete.json',identity,[root/'lfc.npy',root/'axes.npz'])
    print(f'[{corpus}] response matrix {x.shape}',flush=True)
    return root


def fit(corpora,work,rank=128,clip=3.0,seed=19):
    """Source-only PCA in shared LFC coordinates, pooling all source target rows.

    Each target row has equal weight, so larger screens contribute more rows.

    Shrinking projections is an explicit candidate, evaluated against raw transfer.
    There is no use of p-values or validation labels to choose the programs.
    """
    work=Path(work);roots=[dense_screen(c,work) for c in corpora]
    identity={'sources':[file_identity(r/'complete.json') for r in roots],'corpora':corpora,
              'rank':rank,'clip':clip,'seed':seed,'code':file_identity(__file__)['sha256']}
    root=work/'programs'/digest(identity)[:20];root.mkdir(parents=True,exist_ok=True)
    if cache_valid(root/'complete.json',identity):return root
    axes=[np.load(r/'axes.npz') for r in roots]
    genes=np.unique(np.concatenate([a['genes'] for a in axes]))
    blocks=[];masks=[]
    for r,a in zip(roots,axes):
        raw=np.load(r/'lfc.npy',mmap_mode='r')
        block=np.full((len(a['targets']),len(genes)),np.nan,np.float32)
        block[:,np.searchsorted(genes,a['genes'])]=raw
        # Treat target knockdown as unobserved while learning trans-response programs.
        for i,t in enumerate(a['targets']):
            j=np.searchsorted(genes,t)
            if j<len(genes) and genes[j]==t:block[i,j]=np.nan
        np.clip(block,-clip,clip,out=block)
        blocks.append(block)
    x=np.concatenate(blocks);del blocks;gc.collect()
    mean=np.nanmean(x,axis=0);mean=np.nan_to_num(mean)
    # No variance whitening: rare-gene noise should not receive more weight.
    missing=~np.isfinite(x)
    x-=mean[None,:];x[missing]=0
    torch.manual_seed(seed);torch.set_num_threads(8)
    torch.backends.cuda.matmul.allow_tf32=True
    device='cuda' if torch.cuda.is_available() else 'cpu'
    xt=torch.from_numpy(x).to(device);del x;gc.collect()
    print(f'[programs] fitting rank {rank} to {tuple(xt.shape)} on {device}',flush=True)
    # Two source-only EM imputations avoid equating unmeasured genes with null effects.
    missing_t=torch.from_numpy(missing).to(device);del missing
    q=min(rank+16,min(xt.shape)-1)
    for iteration in range(3):
        u,s,v=torch.pca_lowrank(xt,q=q,center=False,niter=3)
        basis=v[:,:rank]
        if iteration<2:
            for start in range(0,len(xt),512):
                z=xt[start:start+512]@basis
                reconstructed=z@basis.T
                mask=missing_t[start:start+512]
                xt[start:start+512][mask]=reconstructed[mask]
        print(f'[programs] EM iteration {iteration+1}, singular values {s[:4].tolist()}',flush=True)
    np.savez(root/'model.npz',genes=genes,mean=mean,basis=basis.cpu().numpy(),singular_values=s.cpu().numpy())
    atomic_json(root/'metadata.json',identity)
    complete(root/'complete.json',identity,[root/'model.npz',root/'metadata.json'])
    print(f'[programs] model ready {root}',flush=True)
    return root


class ProgramLibrary:
    def __init__(self,base,model,*,rank=64,residual=0.0,center=1.0):
        self.base=base;self.model=Path(model);meta=json.loads((self.model/'metadata.json').read_text())
        self.corpora=meta['corpora'];a=np.load(self.model/'model.npz')
        self.genes=a['genes'];self.mean=a['mean'];self.basis=a['basis'][:,:rank]
        self.rank=rank;self.residual=residual;self.center=center
        if not 0<=residual<=1:raise ValueError('Residual mixing must be in [0,1]')
        self.cache={}

    def predict(self,target,genes,ctrl_cpm,**kwargs):
        shrink=kwargs.pop('shrink',.9)
        # Learn/project on the full reference axis before mapping to target context.
        raw=self.base.predict(target,self.genes,np.full(len(self.genes),100.),shrink=1.,
                              require_significance=False,max_genes=0,cpm_gate=0.)
        raw=np.clip(raw,-3,3)
        j=np.searchsorted(self.genes,target)
        cis=raw[j] if j<len(raw) and self.genes[j]==target else None
        centered=raw-self.mean
        if cis is not None:centered[j]=0
        projected=(centered@self.basis)@self.basis.T+self.center*self.mean
        output=self.residual*raw+(1-self.residual)*projected
        if cis is not None:output[j]=cis
        idx=np.searchsorted(self.genes,genes);valid=idx<len(self.genes)
        valid[valid]&=self.genes[idx[valid]]==genes[valid]
        result=np.zeros(len(genes));result[valid]=output[idx[valid]]*shrink
        result[np.asarray(ctrl_cpm)<.5]=0
        return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--corpora',default='replogle_k562_gwps,xatlas_hct116');p.add_argument('--work',type=Path,default=DATA/'campaign/20260910');p.add_argument('--rank',type=int,default=128)
    a=p.parse_args();print(fit(a.corpora.split(','),a.work,a.rank))
