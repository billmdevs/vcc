"""Guide-supervised regression with matched batch controls and target holdouts.

KOLF library batches confound target identity. Controls are matched within batch,
normal equations remove training-target means separately per batch, and source
selection requires WITHIN-batch discrimination. Predictions use a zero-intercept
map. A source guide result remains distinct from cross-context/official scoring.
"""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json,time,subprocess,sys
from pathlib import Path
import numpy as np,pandas as pd,torch
from vcc26.atlas import profile
from vcc26.challenge import panel
from vcc26.bench import pds
from vcc26.provenance import stable_seed,file_identity,atomic_json


def metrics(pred,truth,genes,targets,batches):
 exclude=np.isin(genes,targets);x=pred[:,~exclude];y=truth[:,~exclude];by_batch={}
 for b in np.unique(batches):
  rows=batches==b
  if rows.sum()>1:by_batch[str(b)]=dict(targets=int(rows.sum()),pds=float(pds(pred[rows],truth[rows],exclude)))
 return dict(pds=float(pds(pred,truth,exclude)),within_batch_pds=float(sum(v['targets']*v['pds'] for v in by_batch.values())/sum(v['targets'] for v in by_batch.values())),by_batch=by_batch,sse_vs_zero=float(np.sum((x-y).astype('float64')**2)/max(np.sum(y.astype('float64')**2),1e-12)),cosine=float(np.mean(np.sum(x*y,axis=1)/np.maximum(np.linalg.norm(x,axis=1)*np.linalg.norm(y,axis=1),1e-12))))


def build_effects(root,out,representation,batch_file):
 meta=pd.read_csv(root/'guides.csv');allgenes=np.load(root/'genes.npy');mask=np.load(root/'measured.npy');genes=allgenes[mask];raw=np.load(root/(representation+'.npy'),mmap_mode='r');b=np.load(batch_file)
 if not np.array_equal(b['genes'],allgenes) or not np.array_equal(b['guide_ids'],meta.guide):raise ValueError('Batch-reference axis mismatch')
 batch=b['guide_batch'];pure=b['guide_purity']>=.999;references=b[representation][:,:,mask];nctrl=b['cells'];pooled=(references*nctrl[:,:,None]).sum(1)/nctrl.sum(1)[:,None];control_p=pooled/pooled.sum(1,keepdims=True)
 targets=[];rows=[];counts=[];target_batch=[]
 for t,part in meta[meta.target.ne('NTC')&meta.target.notna()].groupby('target'):
  part=part.sort_values('guide');rr=part.index.to_numpy()
  if len(part)!=3 or part.cells.min()<25 or not pure[rr].all() or len(np.unique(batch[rr]))!=1:continue
  targets.append(t);rows.append(rr);counts.append(part.cells.to_numpy());target_batch.append(batch[rr[0]])
 rows=np.array(rows);counts=np.array(counts);targets=np.array(targets);target_batch=np.array(target_batch);effects=np.empty((len(rows),3,len(genes)),dtype='float32');gi={g:i for i,g in enumerate(genes)}
 for start in range(0,len(rows),128):
  rr=rows[start:start+128];v=np.asarray(raw[rr.reshape(-1)],dtype='float64')[:,mask].reshape(len(rr),3,len(genes));refs=references[target_batch[start:start+len(rr)]];means=(v+5*refs)/(counts[start:start+len(rr),:,None]+5)
  effects[start:start+len(rr)]=(profile(means)-profile(refs)).astype('float32')
 for i,t in enumerate(targets):
  if t in gi:effects[i,:,gi[t]]=0
 deploy_targets=[];deploy_rows=[];deploy_batch=[]
 eligible=meta.target.ne('NTC')&meta.target.notna()&meta.cells.ge(25)&pure
 for t,part in meta[eligible].groupby('target'):
  rr=part.index.to_numpy()
  if len(np.unique(batch[rr]))!=1:continue
  deploy_targets.append(t);deploy_rows.append(rr);deploy_batch.append(batch[rr[0]])
 deploy_batch=np.array(deploy_batch);deploy=np.empty((len(deploy_targets),len(genes)),dtype='float32')
 for i,rr in enumerate(deploy_rows):
  ref=pooled[deploy_batch[i]];v=np.asarray(raw[rr],dtype='float64')[:,mask];means=(v+5*ref[None,:])/(meta.loc[rr,'cells'].to_numpy()[:,None]+5);deploy[i]=(profile(means).mean(0)-profile(ref)).astype('float32')
  if deploy_targets[i] in gi:deploy[i,gi[deploy_targets[i]]]=0
 np.save(out/'guide_effects.npy',effects);np.save(out/'deploy_profiles.npy',deploy)
 np.savez_compressed(out/'axes.npz',targets=targets,genes=genes,batches=target_batch,control_p=control_p,deploy_targets=np.array(deploy_targets),deploy_batch=deploy_batch)
 return targets,genes,effects,target_batch,control_p,np.array(deploy_targets),deploy,deploy_batch


def main(a):
 a.out.mkdir(parents=True,exist_ok=True);started=time.time();root=a.guides
 if not (root/'complete.json').exists():raise ValueError('Guide import incomplete')
 identity=dict(source=file_identity(root/'complete.json'),batch_controls=file_identity(a.batch_controls),script=file_identity(__file__),representation=a.representation,seed=20261001,ridges=[.1,1.,10.],mixes=[.25,.5,1.],nuisance='batch-matched controls; batch-centered training covariance; zero-intercept prediction; within-batch PDS gate')
 atomic_json(a.out/'experiment.json',identity)
 ts,genes,e,batches,control,deploy_targets,deploy,deploy_batch=build_effects(root,a.out,a.representation,a.batch_controls)
 challenge=np.isin(ts,panel());valid=np.array([stable_seed(20261001,'guide-regression-validation',str(t))%5==0 for t in ts])&~challenge;train=~(valid|challenge)
 torch.set_num_threads(8);torch.set_float32_matmul_precision('highest');device='cuda';g=len(genes);xx=torch.zeros((g,g),device=device);xy=torch.zeros_like(xx);centers=[]
 # Remove common batch patterns before estimating cross-gene relationships.
 # Independent target-pair permutations within batch are the appropriate null.
 for b in np.unique(batches):
  rows=train&(batches==b);center=e[rows].mean((0,1));centers.append(center);training=torch.as_tensor(e[rows]-center,dtype=torch.float32,device=device)
  for j in range(3):
   x=(training[:,(j+1)%3]+training[:,(j+2)%3])*.5;y=training[:,j];xx.addmm_(x.T,x);xy.addmm_(x.T,y)
  del training,x,y
 np.save(a.out/'training_batch_centers.npy',np.array(centers));torch.cuda.empty_cache();scale=float(torch.trace(xx)/g);history=[];best=None
 baseline=[metrics((e[valid,(j+1)%3]+e[valid,(j+2)%3])*.5,e[valid,j],genes,ts[valid],batches[valid]) for j in range(3)]
 print('TRAIN',int(train.sum()),'VALID',int(valid.sum()),'CHALLENGE',int(challenge.sum()),'GENES',g,'baseline',json.dumps(baseline),'seconds',round(time.time()-started),flush=True)
 xval=[torch.as_tensor((e[valid,(j+1)%3]+e[valid,(j+2)%3])*.5,device=device) for j in range(3)]
 for ridge in [.1,1.,10.]:
  gram=xx.clone();gram.diagonal().add_(ridge*scale);chol=torch.linalg.cholesky(gram);del gram;w=torch.cholesky_solve(xy,chol);del chol;predicted=[(x@w).cpu().numpy() for x in xval]
  for mix in [.25,.5,1.]:
   ms=[metrics((1-mix)*((e[valid,(j+1)%3]+e[valid,(j+2)%3])*.5)+mix*predicted[j],e[valid,j],genes,ts[valid],batches[valid]) for j in range(3)]
   error=float(np.mean([m['sse_vs_zero'] for m in ms]));gain=float(np.mean([m['within_batch_pds']-b['within_batch_pds'] for m,b in zip(ms,baseline)]))
   passed=all(m['within_batch_pds']>=b['within_batch_pds']-.003 for m,b in zip(ms,baseline)) and gain>=.003 and error<float(np.mean([b['sse_vs_zero'] for b in baseline]))-.01
   rec=dict(ridge=ridge,mix=mix,metrics=ms,mean_sse=error,mean_within_batch_pds_gain=gain,gate=passed);history.append(rec);print('VALIDATE',json.dumps(rec),flush=True)
   if passed and (best is None or error<best['mean_sse']):best=rec;np.save(a.out/'weights.npy',w.cpu().numpy());atomic_json(a.out/'selected.json',best)
  del w,predicted;torch.cuda.empty_cache();atomic_json(a.out/'validation.json',history)
 result=dict(identity=identity,baseline=baseline,validation=history,selected=best,train_targets=int(train.sum()),validation_targets=int(valid.sum()),challenge_targets=int(challenge.sum()),genes=g)
 if best:
  del xx,xy,xval;torch.cuda.empty_cache();w=torch.as_tensor(np.load(a.out/'weights.npy'),device=device);tests=[]
  for j in range(3):
   b=(e[challenge,(j+1)%3]+e[challenge,(j+2)%3])*.5;q=(torch.as_tensor(b,device=device)@w).cpu().numpy();q=(1-best['mix'])*b+best['mix']*q
   tests.append(dict(guide=j,baseline=metrics(b,e[challenge,j],genes,ts[challenge],batches[challenge]),candidate=metrics(q,e[challenge,j],genes,ts[challenge],batches[challenge])))
  result['challenge_guide_test']=tests;denoised=np.empty_like(deploy)
  for start in range(0,len(deploy),128):
   x=deploy[start:start+128];q=(torch.as_tensor(x,device=device)@w).cpu().numpy();denoised[start:start+len(x)]=(1-best['mix'])*x+best['mix']*q
  lfc=np.empty_like(denoised)
  for b in np.unique(deploy_batch):
   rows=deploy_batch==b;p=control[b];q=np.maximum(np.expm1(profile(p)[None,:]+denoised[rows]),0);q/=np.maximum(q.sum(1,keepdims=True),1e-12)
   with np.errstate(divide='ignore',invalid='ignore'):v=np.log2(q/np.maximum(p[None,:],1e-15))
   v=np.clip(np.nan_to_num(v,nan=0,posinf=3,neginf=-3),-3,3);v[:,p==0]=0;lfc[rows]=v
  np.savez_compressed(a.out/'source_effects.npz',targets=deploy_targets,genes=genes,lfc=lfc,control_p_by_batch=control,target_batch=deploy_batch,profile_effects=denoised)
 result['seconds']=time.time()-started;atomic_json(a.out/'results.json',result);print('COMPLETE',json.dumps({k:v for k,v in result.items() if k not in ['identity','validation']}),flush=True)
 if best and a.transfer:
  subprocess.run([sys.executable,'-u',str(Path(__file__).resolve().parents[1] / 'eval' / 'kolf_count_bench.py'),'--inputs',str(Path.home()/'vcc-data/campaign/20261001/kolf_zscore'),'--source-effects',str(a.out/'source_effects.npz'),'--out',str(a.out/'transfer')],check=True)
  subprocess.run([sys.executable,'-u',str(Path(__file__).resolve().parents[1] / 'models' / 'kolf_operator_transfer.py'),'--model',str(a.out),'--inputs',str(Path.home()/'vcc-data/campaign/20261001/kolf_zscore'),'--out',str(a.out/'operator_transfer')],check=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--guides',type=Path,default=Path.home()/'vcc-data/corpora/kolf2026/guides');p.add_argument('--batch-controls',type=Path,default=Path.home()/'vcc-data/campaign/20261001/kolf_batch_controls.npz');p.add_argument('--representation',choices=['raw','cpm'],default='raw');p.add_argument('--out',type=Path,required=True);p.add_argument('--transfer',action='store_true');main(p.parse_args())
