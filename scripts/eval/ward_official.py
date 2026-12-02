"""Confirm the frozen Ward model with actual cells and all official metrics.
No selection or fitting uses the evaluated contexts. A proxy PDS decrease alone
need not imply overall regression; report the full trade-off without forecasting
hidden leaderboard scores.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json,sys,gc
from pathlib import Path
import numpy as np
import anndata as ad
import torch
from emission_probe import run,parse_arm
from ward_context_model import Calibrator,features,predict
from vcc26.provenance import atomic_json,file_identity
DATA=DATA_ROOT
LOC={
 'H1':('campaign/20260909/fixtures/H1-8b792aeda4504351','campaign/20260909/evaluation/H1-8b792aeda4504351-ab4712ba919c','campaign/20261001/confirm_kolf_zscore/H1'),
 'jurkat':('campaign/20260911/fixtures/jurkat_100','campaign/20260911/confirmation/evaluation/jurkat_100','campaign/20261001/confirm_kolf_zscore/jurkat'),
 'hepg2':('campaign/20260911/fixtures/hepg2_100','campaign/20261001/hepg2_scorer','campaign/20261001/confirm_kolf_norm_hepg2/hepg2')}

def main(a):
 torch.set_num_threads(8);a.out.mkdir(parents=True,exist_ok=True);pars=np.load(a.model/'feature_parameters.npz');model=Calibrator();model.load_state_dict(torch.load(a.model/'model.pt',map_location='cpu',weights_only=True));model.eval();mean=torch.as_tensor(pars['mean']);std=torch.as_tensor(pars['std']);idx={g:i for i,g in enumerate(pars['genes'])};records=[]
 atomic_json(a.out/'experiment.json',dict(model=file_identity(a.model/'model.pt'),selection=file_identity(a.model/'selected.json'),script=file_identity(__file__),prediction_script=file_identity(Path(__file__).resolve().parents[1] / 'models' / 'ward_context_model.py'),contexts=a.contexts,seeds=a.seeds,gate='All six official metrics measured; aggregate and per-context tradeoffs; no hidden-board claim'))
 for context in a.contexts.split(','):
  fixture,scorer,previous=(DATA/p for p in LOC[context]);root=a.out/context;root.mkdir(exist_ok=True)
  z=np.load(previous/'baseline.npz');genes=z['genes'];targets=z['targets'];base=z['lfc'];vis=ad.read_h5ad(fixture/'visible.h5ad');p=np.asarray(vis.X.sum(0)).ravel().astype(float);p/=p.sum();assert np.array_equal(vis.var_names,genes)
  keep=np.array([g in idx for g in genes]);ix=np.array([idx.get(g,0) for g in genes]);center=pars['center'][ix];f=features(base,p,targets,genes,center)
  candidate=predict(model,f,p,mean,std,'cpu',True);candidate[:,~keep]=base[:,~keep]
  # The model's training forward pass caps the LFC used to realize cells at +/-6.
  candidate=np.clip(candidate,-6,6)
  assert np.isfinite(candidate).all();np.savez_compressed(root/'candidate.npz',genes=genes,targets=targets,lfc=candidate)
  del vis,f;gc.collect()
  for seed in map(int,a.seeds.split(',')):
   for tag,work,path in [('baseline',previous,previous/'baseline.npz'),('candidate',root,root/'candidate.npz')]:
    spec=f'{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,pool:visible,seed:{seed}'
    r=run(parse_arm(spec),fixture,work,path,scorer);records.append(dict(context=context,variant=tag,seed=seed,**r));atomic_json(a.out/'results.json',records)
 if len(records):
  summary=[]
  for context in a.contexts.split(','):
   rr=[r for r in records if r['context']==context];b=[r for r in rr if r['variant']=='baseline'];c=[r for r in rr if r['variant']=='candidate'];summary.append(dict(context=context,baseline=float(np.mean([r['overall'] for r in b])),candidate=float(np.mean([r['overall'] for r in c])),delta={k:float(np.mean([r[k] for r in c])-np.mean([r[k] for r in b])) for k in ['overall','pds','mse','nmae','fid','reach','jac']}))
  atomic_json(a.out/'summary.json',summary);print('SUMMARY',json.dumps(summary),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--model',type=Path,default=DATA/'campaign/20261001_blog_review/ward/rank_model');p.add_argument('--out',type=Path,required=True);p.add_argument('--contexts',default='H1,jurkat,hepg2');p.add_argument('--seeds',default='0');main(p.parse_args())
