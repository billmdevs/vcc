"""Audit the frozen context model: held targets, conditioning ablations, guide replication.
These are effect-matrix diagnostics, not official six-metric scores.
"""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import json
import numpy as np
import torch
from ward_context_model import Calibrator,features,predict,metrics,ROOT,DATA
from vcc26.atlas import profile,realize
from vcc26.provenance import atomic_json

def main():
 torch.set_num_threads(8);root=ROOT/'rank_model';z=np.load(ROOT/'counts.npz');pars=np.load(root/'feature_parameters.npz');model=Calibrator();model.load_state_dict(torch.load(root/'model.pt',map_location='cpu',weights_only=True));model.eval();mean=torch.as_tensor(pars['mean']);std=torch.as_tensor(pars['std']);genes=pars['genes'];targets=z['targets'];measured=z['measured'];guide=z['guide'][:,:,:,measured].astype(float);ctrl=z['control'][:,:,measured];valid=z['cells'].min(2)>=10;cp=ctrl.sum(1);cp/=cp.sum(1,keepdims=True);baseline=np.load(ROOT/'hybrid_base.npy')[:,measured]
 design=json.loads((root/'experiment.json').read_text());held=set(design['held_targets']);results=[]
 for c,ctx in enumerate(z['contexts']):
  if ctx not in design['test_contexts']:continue
  for subset,select in [('all',np.ones(len(targets),bool)),('held_targets',np.array([t in held for t in targets]))]:
   rows=np.flatnonzero(valid[c]&select)
   if len(rows)<2:continue
   ts=targets[rows];base=baseline[rows].copy();base[:,cp[c]*1e6<.5]=0;truth=profile(guide[c,rows].sum(1))-profile(ctrl[c].sum(0));f=features(base,cp[c],ts,genes,pars['center']);arms={'baseline':base}
   arms['conditioned']=predict(model,f,cp[c],mean,std,'cpu',True)
   ff=f.copy();ff[:,:,4:6]=0;arms['no_context_deviation']=predict(model,ff,cp[c],mean,std,'cpu',True)
   # Replace all basal-expression inputs with the training-context mean.
   xx={g:i for i,g in enumerate(genes)};ti=np.array([xx.get(t,0) for t in ts]);ff[:,:,2]=pars['center'];ff[:,:,3]=pars['center'][ti,None];arms['mean_context_features']=predict(model,ff,cp[c],mean,std,'cpu',True)
   for tag,lfc in arms.items():results.append(dict(context=str(ctx),subset=subset,n_targets=len(rows),arm=tag,**metrics(realize(cp[c],np.clip(lfc,-6,6)),truth,genes,ts)))
 atomic_json(root/'audit.json',results)
 # Independent construct responses use DISJOINT cutting-control target pools.
 replication=[]
 for c,ctx in enumerate(z['contexts']):
  rows=np.flatnonzero(valid[c]);ts=targets[rows];a=profile(guide[c,rows,0])-profile(ctrl[c,0]);b=profile(guide[c,rows,1])-profile(ctrl[c,1]);m=metrics(a,b,genes,ts);replication.append(dict(context=str(ctx),targets=len(rows),guide_pds=m['pds'],guide_cosine=m['cosine'],median_cells_per_guide=float(np.median(z['cells'][c,rows]))))
 atomic_json(ROOT/'guide_replication.json',replication);print(json.dumps({'audit':results,'replication':replication},indent=2))
if __name__=='__main__':main()
