"""Stream KOLF once into guide-level counts and per-cell CPM sums.

This retains independent intervention replicates on the full measured challenge
axis. It never treats guide replication as cross-study or cross-context proof.
Both representations are kept: raw pooled counts for scorer-like profiles and
per-cell CPM for the diagnostic that motivated the experiment.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import h5py,numpy as np,pandas as pd
from import_kolf_atlas import MetadataFile,plan,read_plan,URL
from vcc26.challenge import axis
from vcc26.provenance import atomic_json,complete,file_identity


def main(a):
 a.out.mkdir(parents=True,exist_ok=True);marker=a.out/'complete.json'
 if marker.exists():print('Already complete',flush=True);return
 start_time=time.time()
 with h5py.File(MetadataFile(),'r') as f,ThreadPoolExecutor(max_workers=2) as pool:
  source_genes=f['var/_index'].asstr()[:];genes=axis();index={g:i for i,g in enumerate(genes)};mapping=np.array([index.get(g,-1) for g in source_genes]);measured=np.zeros(len(genes),bool);measured[mapping[mapping>=0]]=True
  if len(np.unique(mapping[mapping>=0]))!=int((mapping>=0).sum()):raise ValueError('Duplicate mapped genes')
  guides=f['obs/gRNA/categories'].asstr()[:];codes=f['obs/gRNA/codes'][:].astype('int32');tc=f['obs/gene_target/codes'][:];targets=f['obs/gene_target/categories'].asstr()[:];totals=f['obs/total_counts'][:].astype('float64')
  if np.any(codes<0) or np.any(tc<0) or np.any(totals<=0):raise ValueError('Invalid cell metadata')
  pairs=pd.DataFrame({'guide':codes,'target':tc}).drop_duplicates()
  if pairs.guide.duplicated().any():raise ValueError('Guide assigned multiple targets')
  labels=np.full(len(guides),'',dtype=object);labels[pairs.guide.to_numpy()]=targets[pairs.target.to_numpy()]
  cells=np.bincount(codes,minlength=len(guides));shape=(len(guides),len(genes))
  arrays={}
  for name,dtype in [('raw','uint64'),('cpm','float32')]:
   path=a.out/(name+'.npy');arrays[name]=np.lib.format.open_memmap(path,mode='r+' if path.exists() else 'w+',shape=shape,dtype=dtype,fortran_order=True)
  (a.out/'batches').mkdir(exist_ok=True);x=f['layers/counts'];ptr=x['indptr'][:];downloaded=0
  print('GUIDES',len(guides),'genes',int(measured.sum()),'cells',len(codes),flush=True)
  for start in range(0,len(source_genes),a.batch_genes):
   stop=min(start+a.batch_genes,len(source_genes));mark=a.out/'batches'/f'{start:05d}.json'
   if mark.exists():continue
   lo,hi=int(ptr[start]),int(ptr[stop])
   if hi>lo and np.any(mapping[start:stop]>=0):
    dp=plan(x['data'],lo,hi);ip=plan(x['indices'],lo,hi);fd=pool.submit(read_plan,dp);fi=pool.submit(read_plan,ip);values,bd=fd.result();rows,bi=fi.result();downloaded+=bd+bi
    if np.any(values<0) or not np.isfinite(values).all() or np.any(values!=np.floor(values)):raise ValueError('Invalid count values')
    if len(rows) and (rows.min()<0 or rows.max()>=len(codes)):raise ValueError('Invalid sparse rows')
    for j in range(start,stop):
     col=mapping[j]
     if col<0:continue
     left,right=int(ptr[j])-lo,int(ptr[j+1])-lo;rr=rows[left:right];v=values[left:right]
     sums=np.bincount(codes[rr],weights=v,minlength=len(guides))
     if np.max(sums,initial=0)>2**53:raise ValueError('Raw sums exceed exact float64 integer range')
     arrays['raw'][:,col]=sums.astype('uint64');arrays['cpm'][:,col]=np.bincount(codes[rr],weights=v/totals[rr]*1e6,minlength=len(guides)).astype('float32')
   for arr in arrays.values():arr.flush()
   atomic_json(mark,dict(start=start,stop=stop,bytes_this_run=downloaded))
   print('GENES',stop,len(source_genes),'GB',round(downloaded/1e9,2),'seconds',round(time.time()-start_time),flush=True)
  np.save(a.out/'genes.npy',genes.astype(str));np.save(a.out/'measured.npy',measured)
  pd.DataFrame(dict(guide=guides,target=labels,cells=cells,raw_depth=np.bincount(codes,weights=totals,minlength=len(guides)))).to_csv(a.out/'guides.csv',index=False)
  complete(marker,dict(source=URL,code=file_identity(__file__),representation='raw counts and sums of per-cell full-source CPM',independence='distinct guides within one study'),[a.out/n for n in ['raw.npy','cpm.npy','genes.npy','measured.npy','guides.csv']],guides=len(guides),measured_genes=int(measured.sum()),seconds=time.time()-start_time)
  print('COMPLETE',flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=DATA_ROOT/'corpora/kolf2026/guides');p.add_argument('--batch-genes',type=int,default=128);main(p.parse_args())
