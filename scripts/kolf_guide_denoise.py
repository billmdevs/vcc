"""Learn from independent KOLF guides, with challenge targets held out.

A diagnostic on 256 uniformly sampled measured genes, not a full-axis competitor.
Fit guides 1+2 -> guide 3 on non-panel targets; choose a ridge on a disjoint source
validation target set only. Report challenge targets once after selection. Source
and held guides share a study; no cross-context or leaderboard claim is possible.
"""
import argparse,json
from pathlib import Path
import numpy as np,torch
from vcc26.challenge import panel
from vcc26.bench import pds
from vcc26.provenance import atomic_json,file_identity,stable_seed


def evaluate(pred,truth,genes,targets):
 exclude=np.isin(genes,targets)
 x=pred[:,~exclude];y=truth[:,~exclude]
 norm=np.linalg.norm(x,axis=1);ny=np.linalg.norm(y,axis=1)
 unit=x/np.maximum(norm[:,None],1e-12)
 return dict(pds=float(pds(pred,truth,exclude)),sse_vs_zero=float(np.sum((x-y)**2)/max(np.sum(y*y),1e-12)),mean_cosine=float(np.mean(np.sum(x*y,axis=1)/np.maximum(norm*ny,1e-12))),between=float((np.sum(unit.sum(0)**2)-len(unit))/max(len(unit)*(len(unit)-1),1)))


def main(a):
 a.out.mkdir(parents=True,exist_ok=True);d=np.load(a.input);random=d['random_gene_mask'];genes=d['genes'][random];targets=d['targets'];e=d['profile_effects'][:,:,random];x=e[:,:2].mean(1);y=e[:,2]
 challenge=np.isin(targets,panel());valid=np.array([stable_seed(20261001,'guide-regression-validation',str(t))%5==0 for t in targets])&~challenge;train=~(valid|challenge)
 # Exclude all pilot target genes from the learned input/output space; otherwise
 # a fit could spend capacity predicting direct on-target knockdown.
 cols=~np.isin(genes,targets);genes=genes[cols];x=x[:,cols];y=y[:,cols]
 # This strict exclusion is reported: it can leave substantially fewer than 256
 # genes, so an improvement is an assay-level lead, not full-axis validation.
 torch.set_num_threads(8);device='cuda';xm=x[train].mean(0);ym=y[train].mean(0)
 X=torch.as_tensor(x[train]-xm,dtype=torch.float64,device=device);Y=torch.as_tensor(y[train]-ym,dtype=torch.float64,device=device);xx=X.T@X;xy=X.T@Y;scale=float(torch.trace(xx)/len(genes));eye=torch.eye(len(genes),dtype=torch.float64,device=device)
 base=evaluate(x[valid],y[valid],genes,targets[valid]);records=[];candidates=[]
 for ridge in [.01,.1,1.,10.]:
  w=torch.linalg.solve(xx+ridge*scale*eye,xy).cpu().numpy();prediction=(x[valid]-xm)@w+ym
  for mix in [.25,.5,1.]:
   q=(1-mix)*x[valid]+mix*prediction;r=evaluate(q,y[valid],genes,targets[valid]);record=dict(ridge=ridge,mix=mix,**r);records.append(record)
   if r['pds']>=base['pds']-.003 and r['sse_vs_zero']<base['sse_vs_zero']-.01:candidates.append((r['sse_vs_zero'],record,w))
 selected=min(candidates,key=lambda v:v[0]) if candidates else None
 result=dict(input=file_identity(a.input),script=file_identity(__file__),train_targets=int(train.sum()),validation_targets=int(valid.sum()),challenge_targets=int(challenge.sum()),genes=len(genes),validation_baseline=base,validation=records,selected=selected[1] if selected else None)
 if selected:
  _,record,w=selected;q=(1-record['mix'])*x[challenge]+record['mix']*((x[challenge]-xm)@w+ym)
  result['challenge_baseline']=evaluate(x[challenge],y[challenge],genes,targets[challenge]);result['challenge_prediction']=evaluate(q,y[challenge],genes,targets[challenge]);np.savez_compressed(a.out/'model.npz',w=w,input_mean=xm,output_mean=ym,genes=genes,mix=record['mix'])
 atomic_json(a.out/'results.json',result);print(json.dumps(result,indent=2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
