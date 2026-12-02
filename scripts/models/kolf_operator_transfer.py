"""Test a guide-learned denoising operator on incumbent context-specific effects.

Zero-origin application preserves the zero-response fixed point instead of
injecting KOLF's average treated-cell shift into every new context. This is a
separate hypothesis from transferring KOLF target responses. The KOLF model is
selected on source guides; mixture screening uses reused development contexts.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json
from pathlib import Path
import numpy as np,torch
from vcc26.atlas import realize,profile
from vcc26.evalx.local_suite import suite
from vcc26.provenance import atomic_json,file_identity


class Operator:
 def __init__(self,root):
  d=np.load(root/'source_effects.npz');self.genes=d['genes'];self.index={g:i for i,g in enumerate(self.genes)};self.w=torch.as_tensor(np.load(root/'weights.npy'),device='cuda')
 def transform(self,base,p,genes,weight,normmatch):
  have=np.array([g in self.index for g in genes]);cols=np.array([self.index[g] for g in np.asarray(genes)[have]]);delta=realize(p,base);full=np.zeros((len(base),len(self.genes)),dtype='float32');full[:,cols]=delta[:,have]
  with torch.no_grad():clean=(torch.as_tensor(full,device='cuda')@self.w).cpu().numpy()[:,cols]
  updated=delta.copy();updated[:,have]=(1-weight)*delta[:,have]+weight*clean
  q=np.maximum(np.expm1(profile(p)[None,:]+updated),0);q/=np.maximum(q.sum(1,keepdims=True),1e-12)
  with np.errstate(divide='ignore',invalid='ignore'):lfc=np.log2(q/np.maximum(p[None,:],1e-15))
  lfc=np.nan_to_num(lfc,nan=0,posinf=3,neginf=-3);lfc[:,p==0]=0
  lfc[np.ptp(np.asarray(base)[:,p>0],axis=1)==0]=0
  if normmatch:lfc*=np.linalg.norm(base,axis=1,keepdims=True)/np.maximum(np.linalg.norm(lfc,axis=1,keepdims=True),1e-12)
  return np.clip(lfc,-3,3)


def main(a):
 a.out.mkdir(parents=True,exist_ok=True);torch.set_num_threads(8);torch.set_float32_matmul_precision('highest');operator=Operator(a.model)
 settings=[dict(weight=w,normmatch=n) for w in [.1,.25,.5] for n in [False,True]];records=[];selected=[]
 atomic_json(a.out/'experiment.json',dict(model=file_identity(a.model/'results.json'),weights=file_identity(a.model/'weights.npy'),script=file_identity(__file__),profile_math=file_identity(realize.__code__.co_filename),settings=settings,operator='zero-origin; no KOLF intercept',notes='Reused development contexts; no private score forecast.'))
 for path in sorted(a.inputs.glob('*_inputs.npz')):
  d=np.load(path);base=d['baseline'];own={g:i for i,g in enumerate(d['genes'])}
  for arm in [dict(weight=0,normmatch=False)]+settings:
   candidate=operator.transform(base,d['control_p'],d['genes'],**arm) if arm['weight'] else base
   pred=realize(d['control_p'],candidate)
   for i,t in enumerate(d['targets']):
    if t in own:pred[i,own[t]]=0
   raw,sc=suite(pred,d['truth_a'],d['truth_b'],genes=d['genes'],targets=d['targets']);r=dict(context=path.stem,**arm,**raw,between=sc['between']);records.append(r);print('FAST',json.dumps(r),flush=True)
  atomic_json(a.out/'fast.json',records)
 for arm in settings:
  pairs=[]
  for c in {r['context'] for r in records}:
   b=next(r for r in records if r['context']==c and r['weight']==0);r=next(r for r in records if r['context']==c and all(r[k]==v for k,v in arm.items()));pairs.append((b,r))
  gain=float(np.mean([r['pds']-b['pds'] for b,r in pairs]));passed=all(r['pds']>=b['pds']-.003 and r['nmae']<=b['nmae']+.005 for b,r in pairs) and gain>=.003
  if passed:selected.append((gain,arm))
 best=max(selected,key=lambda v:v[0])[1] if selected else None;atomic_json(a.out/'gate.json',dict(selected=best));print('SELECTED',best,flush=True)
 if best is None or a.fast_only:return
 import anndata as ad
 from emission_probe import run,parse_arm
 data=DATA_ROOT;root=data/'campaign/20261001';locations={'H1':(data/'campaign/20260909/fixtures/H1-8b792aeda4504351',data/'campaign/20260909/evaluation/H1-8b792aeda4504351-ab4712ba919c',root/'confirm_kolf_norm/H1'),
 'jurkat':(data/'campaign/20260911/fixtures/jurkat_100',data/'campaign/20260911/confirmation/evaluation/jurkat_100',root/'confirm_kolf_norm/jurkat'),
 'hepg2':(data/'campaign/20260911/fixtures/hepg2_100',root/'hepg2_scorer',root/'confirm_kolf_norm_hepg2/hepg2')};official=[]
 for ctx,(fixture,scorer,previous) in locations.items():
  d=np.load(previous/'baseline.npz');visible=ad.read_h5ad(fixture/'visible.h5ad')
  if not np.array_equal(visible.var_names,d['genes']):raise ValueError('Gene-axis mismatch')
  p=np.asarray(visible.X.sum(0)).ravel().astype(float);p/=p.sum();candidate=operator.transform(d['lfc'],p,d['genes'],**best);work=a.out/ctx;work.mkdir(exist_ok=True);path=work/'effects.npz';np.savez_compressed(path,targets=d['targets'],genes=d['genes'],lfc=candidate)
  for seed in [0,1]:
   for tag,file,folder in [('baseline',previous/'baseline.npz',previous),('operator',path,work)]:
    result=run(parse_arm(f'{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,pool:visible,seed:{seed}'),fixture,folder,file,scorer);official.append(dict(context=ctx,**result));atomic_json(a.out/'official.json',official)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--model',type=Path,required=True);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--fast-only',action='store_true');main(p.parse_args())
