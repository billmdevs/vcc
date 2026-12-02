"""Development test of independent bulk-RNA source evidence.

Exclude the evaluated cell-line family before aggregating comparisons. Aggregate
within study before across studies, cap uncertain weights, and keep missing genes
on the incumbent. Public KD and KO are not assumed equivalent to CRISPRi; they are
reported separately. No private-board forecast or submission is implemented.
"""
from vcc26.paths import DATA_ROOT
import argparse,json,re
from pathlib import Path
import numpy as np,pandas as pd
from vcc26.atlas import realize
from vcc26.evalx.local_suite import suite
from vcc26.provenance import file_identity,atomic_json


EXCLUDE={'orion_hek293t':r'hek.?293|\b293[tfs]?\b','vcc2025_h1':r'\bh1\b|embryonic stem|hesc|pluripotent|ipsc',
         'nadig_jurkat':r'jurkat','replogle_rpe1':r'rpe.?1|retinal.*pigment'}


def predict_source(meta,lfc,se,genes,targets,querygenes,held,mode):
 gi={g:i for i,g in enumerate(genes)};cols=np.array([gi[g] for g in querygenes]);out=np.zeros((len(targets),len(cols)));have=np.zeros_like(out,dtype=bool)
 eligible=~meta.tissue_name.fillna('').str.contains(EXCLUDE[held],case=False,regex=True)
 if mode=='KD':eligible&=meta.condition.eq('KD')
 source=meta[eligible];coverage=[]
 for i,t in enumerate(targets):
  m=source[source.pert_gene.eq(t)];studies=[];uncertainty=[]
  for _,part in m.groupby('study_accession'):
   rows=part.index.to_numpy();x=np.asarray(lfc[np.ix_(rows,cols)],dtype='float64');e=np.asarray(se[np.ix_(rows,cols)],dtype='float64');valid=np.isfinite(x)&np.isfinite(e)&(e>0)
   weight=np.where(valid,1/(e*e+.25),0);x=np.where(valid,np.clip(x,-3,3),0)
   w=weight.sum(0);mu=(weight*x).sum(0)/np.maximum(w,1e-12)
   # A study's many correlated contrasts must not count as independent evidence.
   variance=1/np.maximum(weight.max(0),1e-12)+(weight*(x-mu)**2).sum(0)/np.maximum(w,1e-12)
   mu[w==0]=np.nan;variance[w==0]=np.nan;studies.append(mu);uncertainty.append(variance)
  if not studies:continue
  x=np.stack(studies);e=np.stack(uncertainty);valid=np.isfinite(x)&np.isfinite(e);w=np.where(valid,1/(e+.25),0);x=np.nan_to_num(x);den=w.sum(0)
  out[i]=(x*w).sum(0)/np.maximum(den,1e-12);have[i]=den>0;coverage.append(dict(target=str(t),studies=len(studies),comparisons=len(m)))
 return out,have,coverage


def main(a):
 a.out.mkdir(parents=True,exist_ok=True);root=DATA_ROOT/'corpora/perturbatlas'
 if not (root/'complete.json').exists():raise ValueError('Import incomplete')
 meta=pd.read_csv(root/'metadata.csv');lfc=np.load(root/'lfc.npy',mmap_mode='r');se=np.load(root/'se.npy',mmap_mode='r');genes=np.load(root/'genes.npy');records=[]
 settings=[dict(mode=mode,weight=w,normmatch=norm) for mode in ['KD','KD_KO'] for w in [.1,.25] for norm in [False,True]]
 atomic_json(a.out/'experiment.json',dict(source=file_identity(root/'complete.json'),script=file_identity(__file__),settings=settings,held_family_exclusion=EXCLUDE,notes='Four reused development contexts; no significance selection; no final/board claim.'))
 for path in sorted(a.inputs.glob('*_inputs.npz')):
  context=path.stem.removesuffix('_inputs');d=np.load(path);base=d['baseline'];own={g:i for i,g in enumerate(d['genes'])}
  source={mode:predict_source(meta,lfc,se,genes,d['targets'],d['genes'],context,mode) for mode in ['KD','KD_KO']}
  for arm in [dict(mode='baseline',weight=0,normmatch=False)]+settings:
   candidate=base.copy();coverage=[]
   if arm['weight']:
    effect,mask,coverage=source[arm['mode']];candidate=np.where(mask,(1-arm['weight'])*base+arm['weight']*effect,base)
    if arm['normmatch']:candidate*=np.linalg.norm(base,axis=1,keepdims=True)/np.maximum(np.linalg.norm(candidate,axis=1,keepdims=True),1e-12)
   candidate=np.clip(candidate,-3,3);pred=realize(d['control_p'],candidate)
   for i,t in enumerate(d['targets']):
    if t in own:pred[i,own[t]]=0
   raw,sc=suite(pred,d['truth_a'],d['truth_b'],genes=d['genes'],targets=d['targets']);rec=dict(context=context,**arm,covered=len(coverage),**raw,between=sc['between']);records.append(rec);print('RESULT',json.dumps(rec),flush=True)
  atomic_json(a.out/(context+'_coverage.json'),{mode:source[mode][2] for mode in source})
  atomic_json(a.out/'results.json',records)
 # Report the frozen gate without re-labeling development as a held-out proof.
 surviving=[]
 for setting in settings:
  pairs=[]
  for context in EXCLUDE:
   b=next(r for r in records if r['context']==context and r['mode']=='baseline');c=next(r for r in records if r['context']==context and all(r[k]==v for k,v in setting.items()));pairs.append((b,c))
  delta=float(np.mean([c['pds']-b['pds'] for b,c in pairs]));passed=all(c['pds']>=b['pds']-.003 and c['nmae']<=b['nmae']+.005 for b,c in pairs) and delta>=.003
  if passed:surviving.append(dict(**setting,mean_pds_gain=delta))
 atomic_json(a.out/'gate.json',dict(surviving=surviving,requires_official_confirmation=True));print('GATE',json.dumps(surviving),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--inputs',type=Path,required=True);main(p.parse_args())
