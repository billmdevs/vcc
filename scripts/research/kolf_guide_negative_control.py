"""Challenge-target audit of the frozen small guide denoiser.

Permuting TRAINING target pairings preserves marginal gene structure while
removing target-matched supervision. A paired target bootstrap conditions on the
fixed reference gallery; it is not a cross-context uncertainty estimate.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json
from pathlib import Path
import numpy as np,torch,pandas as pd
from vcc26.challenge import panel
from vcc26.provenance import stable_seed,atomic_json,file_identity
from kolf_guide_denoise import evaluate


def per_target(pred,real):
 pn=np.linalg.norm(pred,axis=1);rn=np.linalg.norm(real,axis=1);sim=pred@real.T/np.outer(np.maximum(pn,1e-12),np.maximum(rn,1e-12));dist=1-sim;dist[pn==0]=1;dist[:,rn==0]=1;own=np.diag(dist)[:,None]
 return 1-((dist<own).sum(1)+.5*((dist==own).sum(1)-1))/(len(pred)-1)


def main(a):
 a.out.mkdir(parents=True,exist_ok=True);d=np.load(a.input);m=np.load(a.model/'model.npz');report=json.loads((a.model/'results.json').read_text());genes=m['genes'];target=d['targets'];lookup={g:i for i,g in enumerate(d['genes'])};cols=np.array([lookup[g] for g in genes]);e=d['profile_effects'][:,:,cols];x=e[:,:2].mean(1);y=e[:,2];test=np.isin(target,panel());valid=np.array([stable_seed(20261001,'guide-regression-validation',str(t))%5==0 for t in target])&~test;train=~(test|valid)
 batch_meta=pd.read_csv(a.batches);bc=['ALPHA','BETA','GAMMA'];tb=batch_meta.groupby('target')[bc].sum().idxmax(axis=1);batch=np.array([tb[t] for t in target]);train_batch=batch[train]
 q=(1-float(m['mix']))*x[test]+float(m['mix'])*((x[test]-m['input_mean'])@m['w']+m['output_mean']);delta=per_target(q,y[test])-per_target(x[test],y[test]);rng=np.random.default_rng(20261001);boots=delta[rng.integers(len(delta),size=(5000,len(delta)))].mean(1)
 torch.set_num_threads(8);X=torch.as_tensor(x[train]-m['input_mean'],dtype=torch.float64,device='cuda');Y=torch.as_tensor(y[train]-m['output_mean'],dtype=torch.float64,device='cuda');xx=X.T@X;scale=float(torch.trace(xx)/len(genes));gram=xx+report['selected']['ridge']*scale*torch.eye(len(genes),device='cuda',dtype=torch.float64);null=[]
 for i in range(16):
  perm=np.arange(len(Y))
  if a.within_batch:
   for b in np.unique(train_batch):
    rr=np.flatnonzero(train_batch==b);perm[rr]=rng.permutation(rr)
  else:perm=rng.permutation(len(Y))
  yp=Y[torch.as_tensor(perm,device='cuda')];w=torch.linalg.solve(gram,X.T@yp).cpu().numpy();pred=(1-float(m['mix']))*x[test]+float(m['mix'])*((x[test]-m['input_mean'])@w+m['output_mean']);null.append(evaluate(pred,y[test],genes,target[test]))
 result=dict(model=file_identity(a.model/'model.npz'),script=file_identity(__file__),n_targets=int(test.sum()),genes=len(genes),real_model=evaluate(q,y[test],genes,target[test]),conditional_pds_delta=float(delta.mean()),conditional_target_bootstrap_95=np.quantile(boots,[.025,.975]).tolist(),permutation_within_batch=a.within_batch,null_models=null,within_batch_real={str(b):dict(targets=int((batch[test]==b).sum()),baseline=evaluate(x[test][batch[test]==b],y[test][batch[test]==b],genes,target[test][batch[test]==b]),candidate=evaluate(q[batch[test]==b],y[test][batch[test]==b],genes,target[test][batch[test]==b])) for b in np.unique(batch[test])},notes='Fixed training-selected hyperparameters; see permutation_within_batch for null stratification. Bootstrap holds the negative-reference gallery fixed; neither test proves generalization to other contexts.')
 atomic_json(a.out/'results.json',result);print(json.dumps(result,indent=2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--model',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--within-batch',action='store_true');p.add_argument('--batches',type=Path,default=DATA_ROOT/'campaign/20261001/kolf_guide_batches.csv');main(p.parse_args())
