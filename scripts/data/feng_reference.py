"""Auxiliary non-fitness signatures with donor/batch-matched controls.

Fit control CPM using batch and donor intercepts, then compare each target with
its expected control mixture. A 20-cell control prior regularizes shallow means.
These signatures have no inferred DE significance and are labelled accordingly.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import gc,json
import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp
from vcc26.provenance import atomic_json,complete,digest,file_identity
work=DATA_ROOT/'campaign/20260910/feng';source=work/'nonfitness.h5ad';a=ad.read_h5ad(source)
x=sp.csr_matrix(a.X,dtype=np.float64);totals=np.asarray(x.sum(axis=1)).ravel();cpm=x.multiply(1e6/totals[:,None]).tocsr()
labels=a.obs.target_gene.astype(str).to_numpy();control=labels=='non-targeting'
# One-hot main effects, with ridge identifying redundant intercepts.
z=sp.csr_matrix(pd.get_dummies(a.obs[['Batch','Cell_Line']],dtype=float).to_numpy())
z=sp.hstack([np.ones((len(a),1)),z],format='csr');zc=z[control]
penalty=np.eye(z.shape[1])*10.;penalty[0,0]=1e-5
beta=np.linalg.solve((zc.T@zc).toarray()+penalty,(zc.T@cpm[control]).toarray())
targets=np.unique(labels[~control]);codes=pd.Categorical(labels,categories=targets).codes;rows=np.flatnonzero(codes>=0)
groups=sp.csr_matrix((np.ones(len(rows)),(codes[rows],rows)),shape=(len(targets),len(a)))
n=np.asarray(groups.sum(axis=1)).ravel();observed=(groups@cpm).toarray()/n[:,None]
expected=(groups@z).toarray()@beta/n[:,None];expected=np.maximum(expected,.01)
# Posterior mean of each response, centered on its covariate-matched controls.
prior=20.;posterior=(observed*n[:,None]+prior*expected)/(n[:,None]+prior)
lfc=np.log2(posterior/expected).astype(np.float32)
# Coverage follows control expression, independent of response significance.
control_mean=np.asarray(cpm[control].mean(axis=0)).ravel();keep=control_mean>=.5
output=DATA_ROOT/'signatures/feng_nonfitness.de.parquet';genes=a.var_names.to_numpy().astype(str)[keep]
frames=[]
for i,t in enumerate(targets):
 frames.append(pl.DataFrame({'target':[t]*len(genes),'gene':genes,'log2_fold_change':lfc[i,keep], 'p_adj':np.full(len(genes),np.nan),'sig':np.zeros(len(genes),bool)}))
f=pl.concat(frames);f.write_parquet(output,compression='zstd')
identity={'source':file_identity(work/'counts.complete.json'),'code':file_identity(__file__),'prior_cells':prior,'control_definition':'unassigned cells, as in source paper','normalization':'CPM; ridge batch+donor matched controls','scoring_parity':False}
atomic_json(output.with_suffix('.scope.json'),{'identity':identity,'targets':targets.tolist(),'n_targets':len(targets),'n_genes':len(genes),'median_cells':float(np.median(n))})
complete(work/'reference.complete.json',identity,[output,output.with_suffix('.scope.json')])
print(f'[Feng] {len(targets)} targets x {len(genes)} genes; median {np.median(n):.0f} cells; auxiliary signature {output}',flush=True)
