"""Supervised response translation with an untouched target fold.

Fits K562 -> HCT116 and HCT116 -> K562 on public screens only. The held-out
context (H1, RPE1 or HEK293T) is never used, including feature learning.
"""
from vcc26.paths import DATA_ROOT
import gc,json,time
from pathlib import Path
import numpy as np
import torch
from vcc26.provenance import atomic_json,complete,digest,file_identity,stable_seed
from vcc26.deep.sources import select_dense_screen

work=DATA_ROOT/'campaign/20260910'
roots={c:select_dense_screen(c,work) for c in ['replogle_k562_gwps','xatlas_hct116']}
identity={'sources':{c:file_identity(r/'complete.json') for c,r in roots.items()},'code':file_identity(__file__),'rank':256,'seed':29}
root=work/'crossscreen'/digest(identity)[:20];root.mkdir(parents=True,exist_ok=True)
axes={c:np.load(r/'axes.npz') for c,r in roots.items()}
common=np.intersect1d(*(a['targets'] for a in axes.values()))
valid=np.array([stable_seed(29,'target-fold',t)%5==0 for t in common])
print(f'[crossscreen] {len(common)} paired perturbations, {valid.sum()} untouched validation targets',flush=True)
torch.manual_seed(29);torch.set_num_threads(8);torch.backends.cuda.matmul.allow_tf32=True
reports={}
for source,dest in [('replogle_k562_gwps','xatlas_hct116'),('xatlas_hct116','replogle_k562_gwps')]:
 def prepare(c):
  a=axes[c];raw=np.load(roots[c]/'lfc.npy',mmap_mode='r');x=np.array(raw[np.searchsorted(a['targets'],common)])
  for i,t in enumerate(common):
   j=np.searchsorted(a['genes'],t)
   if j<len(a['genes']) and a['genes'][j]==t:x[i,j]=np.nan
  return x
 x=prepare(source);y=prepare(dest);xmean=np.nanmean(x[~valid],axis=0);ymean=np.nanmean(y[~valid],axis=0)
 xmean=np.nan_to_num(xmean);ymean=np.nan_to_num(ymean)
 observed=np.isfinite(y);x=np.clip(np.nan_to_num(x-xmean),-3,3);y=np.clip(np.nan_to_num(y-ymean),-3,3)
 xt=torch.as_tensor(x,device='cuda');yt=torch.as_tensor(y,device='cuda');mask=torch.as_tensor(observed,device='cuda')
 train=torch.as_tensor(~valid,device='cuda');val=~train
 _,_,basis=torch.pca_lowrank(xt[train],q=272,center=False,niter=4);basis=basis[:,:256]
 z=xt@basis;scale=torch.clamp(z[train].std(dim=0),min=1e-5);z/=scale
 gram=z[train].T@z[train];rhs=z[train].T@yt[train]
 validation=[]
 for alpha in [1.,10.,100.,1000.,10000.]:
  weights=torch.linalg.solve(gram+alpha*torch.eye(256,device='cuda'),rhs)
  error=((z[val]@weights-yt[val])**2)[mask[val]].mean().item()
  validation.append({'alpha':alpha,'heldout_mse':error})
 null=(yt[val]**2)[mask[val]].mean().item();best=min(validation,key=lambda a:a['heldout_mse'])
 # Refit regression on all public paired targets with the selected penalty.
 weights=torch.linalg.solve(z.T@z+best['alpha']*torch.eye(256,device='cuda'),z.T@yt)
 np.savez(root/f'{source}_to_{dest}.npz',input_genes=axes[source]['genes'],output_genes=axes[dest]['genes'],
          xmean=xmean,ymean=ymean,basis=basis.cpu().numpy(),scale=scale.cpu().numpy(),weights=weights.cpu().numpy())
 reports[source]={'destination':dest,'validation':validation,'null_mse':null,'selected':best,'n_train':int((~valid).sum()),'n_validation':int(valid.sum())}
 print(f'[{source} -> {dest}] {reports[source]}',flush=True)
 del xt,yt,z,mask,basis,weights,gram,rhs;x=None;y=None;gc.collect();torch.cuda.empty_cache()
metadata={'identity':identity,'corpora':list(roots),'reports':reports,'targets':common.tolist(),'validation_targets':common[valid].tolist()}
atomic_json(root/'metadata.json',metadata);complete(root/'complete.json',identity,[root/'metadata.json',*root.glob('*.npz')])
print(root,flush=True)
