"""Estimate gene-wise reference offsets without validation responses."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import numpy as np,json
from vcc26.provenance import atomic_json,complete,file_identity,digest
work=DATA_ROOT/'campaign/20260910'
corpora=['replogle_k562_gwps','xatlas_hct116'];sources=[];means=[];gene_arrays=[]
for c in corpora:
 r=next((work/'matrices').glob(c+'-*'));a=np.load(r/'axes.npz');x=np.array(np.load(r/'lfc.npy',mmap_mode='r'))
 for i,t in enumerate(a['targets']):
  j=np.searchsorted(a['genes'],t)
  if j<len(a['genes']) and a['genes'][j]==t:x[i,j]=np.nan
 x=np.clip(x,-3,3);means.append(np.nanmean(x,axis=0));gene_arrays.append(a['genes']);sources.append(file_identity(r/'complete.json'))
 print(c,'mean effect quantiles',np.nanquantile(means[-1],[.01,.1,.5,.9,.99]),flush=True)
genes=np.unique(np.concatenate(gene_arrays));values=np.zeros(len(genes));n=np.zeros(len(genes))
for a,m in zip(gene_arrays,means):
 i=np.searchsorted(genes,a);ok=np.isfinite(m);values[i[ok]]+=m[ok];n[i[ok]]+=1
values/=np.maximum(n,1)
identity={'sources':sources,'corpora':corpora,'code':file_identity(__file__),'clip':3.,'method':'equal-screen mean, excluding cis'}
root=work/'source_center'/digest(identity)[:20];root.mkdir(parents=True,exist_ok=True)
np.savez(root/'model.npz',genes=genes,mean=values);atomic_json(root/'metadata.json',identity);complete(root/'complete.json',identity,[root/'model.npz',root/'metadata.json']);print(root,flush=True)
