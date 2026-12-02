"""Import the published non-fitness screen with explicit metadata alignment.

The authors use unassigned cells as controls. Preserve this fact in provenance;
these are auxiliary reference effects, not a new exact-scoring validation set.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import gzip,json,time,gc
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp
import anndata as ad
from vcc26.provenance import atomic_json,complete,file_identity,stable_seed
root=DATA_ROOT/'raw/feng2026';work=DATA_ROOT/'campaign/20260910/feng';work.mkdir(parents=True,exist_ok=True)
metadata=pd.read_csv(root/'GenomeWideScreen_NonFitnessGenes_Cell-Metadata.tsv.gz',sep='\t').set_index('Cell_ID')
metadata.index=metadata.index.str.removeprefix('MP-')
assert metadata.index.is_unique
metadata['target_gene']=metadata.Guide_Call.map(lambda s:s.rsplit('_',1)[0] if s!='unassigned' else 'non-targeting')
source=root/'GenomeWideScreen_NonFitnessGenes_RNA-UMI-Counts.csv.gz'
identity={'source':file_identity(source),'metadata':file_identity(root/'GenomeWideScreen_NonFitnessGenes_Cell-Metadata.tsv.gz'),'code':file_identity(__file__),'control_definition':'author-defined unassigned cells','max_controls':18400}
with gzip.open(source,'rt') as stream:
 cells=np.array(stream.readline().rstrip('\n').split(',')[1:]);assert len(cells)==len(set(cells))
 assert set(cells)==set(metadata.index),'Count/metadata cell identifiers differ'
 metadata=metadata.loc[cells]
 assigned=metadata.target_gene!='non-targeting';counts=metadata.loc[assigned,'target_gene'].value_counts()
 keep=metadata.target_gene.isin(counts[counts>=20].index).to_numpy()
 ctrl=np.flatnonzero(~assigned.to_numpy());rng=np.random.default_rng(29);ctrl=rng.choice(ctrl,min(18400,len(ctrl)),replace=False);keep[ctrl]=True
 selected=np.flatnonzero(keep);obs=metadata.iloc[selected].copy();print(f'[Feng] selected {len(obs)} cells, {len(counts[counts>=20])} targets',flush=True)
 indices=[];data=[];indptr=[0];genes=[];started=time.time()
 for line in stream:
  label,values=line.split(',',1);counts_row=np.fromstring(values,sep=',',dtype=np.int32)
  if len(counts_row)!=len(cells):raise ValueError(f'Malformed count row {label}')
  row=counts_row[selected];nonzero=np.flatnonzero(row)
  genes.append(label.split(':')[1]);indices.append(nonzero.astype(np.int32));data.append(row[nonzero]);indptr.append(indptr[-1]+len(nonzero))
  if len(genes)%2000==0:print(f'[Feng] {len(genes)} genes read in {time.time()-started:.0f}s',flush=True)
 x=sp.csr_matrix((np.concatenate(data),np.concatenate(indices),np.array(indptr)),shape=(len(genes),len(selected))).T.tocsr()
 del data,indices;gc.collect()
 unique,inverse=np.unique(genes,return_inverse=True)
 if len(unique)!=len(genes):x=x@sp.csr_matrix((np.ones(len(genes)),(np.arange(len(genes)),inverse)),shape=(len(genes),len(unique)))
 else:unique=np.asarray(genes)
 totals=np.asarray(x.sum(axis=1)).ravel();features=np.diff(x.indptr);qc=(totals>=1000)&(features>=500)
 x=x[qc].astype(np.int32);obs=obs.iloc[np.flatnonzero(qc)].copy();a=ad.AnnData(x,obs=obs);a.var_names=unique
 a.write_h5ad(work/'nonfitness.h5ad');atomic_json(work/'source.json',identity)
 complete(work/'counts.complete.json',identity,[work/'nonfitness.h5ad',work/'source.json'])
 print(f'[Feng] written {a.shape}, {sum(obs.target_gene=="non-targeting")} controls',flush=True)
