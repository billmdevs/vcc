"""Learn nonlinear cross-screen effect calibration on reserved-target validation."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import json,time
import lightgbm as lgb
import numpy as np
from vcc26.provenance import atomic_json,complete,digest,file_identity,stable_seed
from vcc26.deep.sources import select_dense_screen
work=DATA_ROOT/'campaign/20260910';corpora=['replogle_k562_gwps','xatlas_hct116']
roots=[select_dense_screen(c,work) for c in corpora];axes=[np.load(r/'axes.npz') for r in roots]
targets=np.intersect1d(axes[0]['targets'],axes[1]['targets']);genes=np.intersect1d(axes[0]['genes'],axes[1]['genes'])
x=[]
for r,a in zip(roots,axes):
 m=np.load(r/'lfc.npy',mmap_mode='r');x.append(np.array(m[np.ix_(np.searchsorted(a['targets'],targets),np.searchsorted(a['genes'],genes))]))
valid=np.array([stable_seed(71,'held-out-target',t)%5==0 for t in targets]);train=~valid
stats=[]
for m in x:
 clipped=np.clip(m,-3,3);stats.append((np.nanmean(clipped[train],axis=0),np.nanstd(clipped[train],axis=0),np.nanmean(clipped**2,axis=1)**.5))
rng=np.random.default_rng(71)
def samples(mask,n):
 data=[];ys=[]
 for source in [0,1]:
  rows=rng.choice(np.flatnonzero(mask),n//2);cols=rng.integers(0,len(genes),len(rows));other=1-source
  a=x[source][rows,cols];b=x[other][rows,cols]
  keep=np.isfinite(a)&np.isfinite(b)&(targets[rows]!=genes[cols]);rows=rows[keep];cols=cols[keep];a=a[keep];b=b[keep]
  mean,std,norm=stats[source]
  data.append(np.column_stack([np.clip(a,-3,3),np.abs(a).clip(0,3),mean[cols],std[cols],norm[rows],np.full(len(rows),source)]).astype(np.float32))
  ys.append(np.clip(b,-3,3))
 return np.concatenate(data),np.concatenate(ys)
X,y=samples(train,1500000);V,z=samples(valid,400000)
params=dict(objective='huber',alpha=.8,metric='l2',verbosity=-1,num_threads=8,num_leaves=31,min_data_in_leaf=2000,learning_rate=.05,feature_fraction=1.,seed=71)
model=lgb.train(params,lgb.Dataset(X,label=y),num_boost_round=300,valid_sets=[lgb.Dataset(V,label=z)],callbacks=[lgb.early_stopping(30,verbose=False)])
pred=model.predict(V);report={'n_training_pairs':len(y),'n_validation_pairs':len(z),'n_validation_targets':int(valid.sum()),'best_iteration':model.best_iteration,
 'heldout_mse':float(np.mean((pred-z)**2)),'zero_mse':float(np.mean(z*z)),'raw_transfer_mse':float(np.mean((V[:,0]-z)**2)),
 'sign_accuracy':float(np.mean(np.sign(pred)==np.sign(z))),'raw_sign_accuracy':float(np.mean(np.sign(V[:,0])==np.sign(z)))}
identity={'sources':[file_identity(r/'complete.json') for r in roots],'code':file_identity(__file__),'params':params,'seed':71}
root=work/'response_calibrator'/digest(identity)[:20];root.mkdir(parents=True,exist_ok=True);model.save_model(str(root/'model.txt'))
for i,(c,(mean,std,norm)) in enumerate(zip(corpora,stats)):np.savez(root/f'{c}.npz',genes=genes,mean=mean,std=std)
atomic_json(root/'metadata.json',{'identity':identity,'corpora':corpora,'report':report,'features':['lfc','abs_lfc','source_gene_mean','source_gene_std','target_response_rms','source_index'],'validation_targets':targets[valid].tolist()})
complete(root/'complete.json',identity,[root/'model.txt',root/'metadata.json',*root.glob('*.npz')]);print(report,flush=True);print(root,flush=True)
