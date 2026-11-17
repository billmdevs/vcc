"""Small, guide-resolved KOLF audit with disjoint control-guide references.

Randomly sample measured genes (seed fixed), plus panel target genes to measure
on-target KD. Normalize by the author's full-transcriptome per-cell total counts.
This is an assay diagnostic, not an official MSE estimate or model-class bound.
"""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import h5py,numpy as np,pandas as pd
from import_kolf_atlas import MetadataFile,plan,read_plan,URL
from vcc26.challenge import axis,panel
from vcc26.provenance import atomic_json,stable_seed,file_identity


def stats(x,y):
 x=x.astype('float64');y=y.astype('float64');xx=float(np.sum(x*x));yy=float(np.sum(y*y));xy=float(np.sum(x*y))
 return dict(slope=xy/max(xx,1e-20),cosine=xy/np.sqrt(max(xx*yy,1e-20)))


def main(a):
 a.out.mkdir(parents=True,exist_ok=True);started=time.time();rng=np.random.default_rng(20261001)
 with h5py.File(MetadataFile(),'r') as f,ThreadPoolExecutor(max_workers=2) as pool:
  genes=f['var/_index'].asstr()[:];gi={g:i for i,g in enumerate(genes)}
  guides=f['obs/gRNA/categories'].asstr()[:];codes=f['obs/gRNA/codes'][:].astype('int32')
  if np.any(codes<0):raise ValueError('Missing guides')
  labels=f['obs/gene_target/categories'].asstr()[:];tc=f['obs/gene_target/codes'][:]
  if np.any(tc<0):raise ValueError('Missing targets')
  totals=f['obs/total_counts'][:].astype('float64')
  if np.any(totals<=0):raise ValueError('Nonpositive full-transcriptome depth')
  counts=np.bincount(codes,minlength=len(guides))
  observed=pd.DataFrame({'guide':codes,'target':tc}).drop_duplicates()
  if observed.guide.duplicated().any():raise ValueError('Guide assigned to multiple targets')
  guide_target=np.full(len(guides),'',dtype=object)
  guide_target[observed.guide.to_numpy()]=labels[observed.target.to_numpy()]
  available=np.array(sorted(set(axis())&set(genes)));sample=rng.choice(available,min(a.random_genes,len(available)),replace=False)
  selected=np.array(sorted(set(sample)|set(panel())&set(genes),key=lambda g:gi[g]));columns=[gi[g] for g in selected]
  sums=np.zeros((len(guides),len(selected)),dtype='float64');x=f['layers/counts'];ptr=x['indptr'][:];downloaded=0
  identity=dict(source=URL,random_seed=20261001,random_genes=sample.tolist(),genes=selected.tolist(),script=file_identity(__file__),normalization='per-cell author total_counts, all source genes')
  atomic_json(a.out/'selection.json',identity)
  for j,col in enumerate(columns):
   cache=a.out/'columns'/f'{col:05d}.npy'
   if cache.exists():sums[:,j]=np.load(cache);continue
   lo,hi=int(ptr[col]),int(ptr[col+1]);dp=plan(x['data'],lo,hi);ip=plan(x['indices'],lo,hi)
   rd=pool.submit(read_plan,dp);ri=pool.submit(read_plan,ip);values,bd=rd.result();rows,bi=ri.result();downloaded+=bd+bi
   if not np.isfinite(values).all() or np.any(values<0) or np.any(values!=np.floor(values)):raise ValueError('Invalid raw counts')
   if len(rows) and (rows.min()<0 or rows.max()>=len(codes)):raise ValueError('Invalid sparse indices')
   sums[:,j]=np.bincount(codes[rows],weights=values/totals[rows]*1e6,minlength=len(guides))
   cache.parent.mkdir(exist_ok=True);np.save(cache,sums[:,j])
   if (j+1)%25==0:print('GENES',j+1,len(selected),'GB',round(downloaded/1e9,2),'seconds',round(time.time()-started),flush=True)
  nt=np.flatnonzero(guide_target=='NTC');control=[]
  for split in range(3):
   rows=[r for r in nt if stable_seed(20261001,'guide-ntc',str(guides[r]))%3==split]
   control.append(sums[rows].sum(0)/counts[rows].sum())
  control=np.array(control);targets=[];effects=[];profile_effects=[];cells=[]
  for t in sorted(set(guide_target)-{'NTC',''}):
   rows=np.flatnonzero(guide_target==t);rows=rows[np.argsort(guides[rows])]
   if len(rows)!=3 or np.any(counts[rows]<25):continue
   means=(sums[rows]+5*control)/(counts[rows,None]+5)
   lfc=np.log2((means+.01)/(control+.01));lfc=np.clip(lfc,-5,5)
   targets.append(t);effects.append(lfc);profile_effects.append(np.log1p(.05*means)-np.log1p(.05*control));cells.append(counts[rows])
  effects=np.stack(effects);profile_effects=np.stack(profile_effects);targets=np.array(targets);rand=np.isin(selected,sample)
  own={g:i for i,g in enumerate(selected)};kd=[]
  for i,t in enumerate(targets):
   if t in own:kd.extend(effects[i,:,own[t]].tolist());effects[i,:,own[t]]=0;profile_effects[i,:,own[t]]=0
  reports={};
  for name,mask in [('all',np.ones(len(targets),bool)),('challenge',np.isin(targets,panel()))]:
   e=effects[mask][:,:,rand];pairs=[]
   for j,k in [(0,1),(0,2),(1,2)]:
    u,v=e[:,j],e[:,k]
    pairs.append(dict(guides=[j+1,k+1],raw=stats(u,v),target_centered=stats(u-u.mean(0),v-v.mean(0))))
   reports[name]=dict(targets=int(mask.sum()),random_genes=int(rand.sum()),pairs=pairs)
  reports['log1p_50k_cpm_effects']={}
  for name,mask in [('all',np.ones(len(targets),bool)),('challenge',np.isin(targets,panel()))]:
   e=profile_effects[mask][:,:,rand];pairs=[]
   for j,k in [(0,1),(0,2),(1,2)]:
    u,v=e[:,j],e[:,k];pairs.append(dict(guides=[j+1,k+1],raw=stats(u,v),target_centered=stats(u-u.mean(0),v-v.mean(0))))
   reports['log1p_50k_cpm_effects'][name]=dict(targets=int(mask.sum()),pairs=pairs)
  reports['on_target_log2_kd']=dict(guides=len(kd),median=float(np.median(kd)),fraction_negative=float(np.mean(np.array(kd)<0)))
  np.savez_compressed(a.out/'guide_effects.npz',targets=targets,genes=selected,effects=effects,profile_effects=profile_effects,cells=np.array(cells),random_gene_mask=rand,control_cpm=control)
  reports['notes']='Three distinct guides and disjoint NTC guide groups. Shared culture/protocol can still correlate errors. Uniform random measured genes; own-target values zeroed. Log-ratio floor .01 CPM and cap 5; not comparable as a universal reliability statistic.'
  atomic_json(a.out/'results.json',reports);print('RESULT',json.dumps(reports),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--random-genes',type=int,default=256);main(p.parse_args())
