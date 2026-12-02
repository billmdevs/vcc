"""A response-enriched K562 panel with selection and scoring in disjoint cells.

Replay the atlas RNG, including reservoir draws, to reconstruct its split. Rank
responses using half A only, then draw actual cells from half B for evaluation.
Visible controls are sampled from A; scored controls from B. This is a random-cell
replicate test, not an independent experiment or guide-level holdout.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import json
import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from vcc26 import challenge
from vcc26.atlas import Screen,profile
from vcc26.provenance import atomic_json,complete,file_identity,stable_seed
from pseudobulk_atlas import column,normalize_label,SEED

DATA=DATA_ROOT;ROOT=DATA/'campaign/20260911'
def build():
    out=ROOT/'fixtures/k562_response_100';out.mkdir(parents=True,exist_ok=True)
    if (out/'complete.json').exists():return out
    source=DATA/'raw/replogle/ReplogleWeissman2022_K562_gwps.h5ad'
    atlas=Screen.load('replogle_k562_gwps');axis=challenge.axis();gene_idx=np.flatnonzero(atlas.measured);genes=axis[gene_idx]
    candidates=json.loads((ROOT/'spectral/panels.json').read_text())['panels']['replogle_k562_gwps']
    candidates=[t for t in candidates if int(atlas.targets.iloc[atlas.row[t]].cells_b)>=100]
    sums=atlas.halves(candidates,gene_idx);ctrl=atlas.control_halves(gene_idx)
    selection=profile(sums[0])-profile(ctrl[0]);idx={g:i for i,g in enumerate(genes)}
    for i,t in enumerate(candidates):
        if t in idx:selection[i,idx[t]]=0
    targets=sorted(np.asarray(candidates)[np.argsort(-np.sum(selection**2,axis=1))[:100]].tolist())
    with h5py.File(source) as f:
        labels=np.array([normalize_label(t) for t in column(f['obs'],'gene')]);n=len(labels)
        halves=np.empty(n,np.uint8);rng=np.random.default_rng(stable_seed(SEED,'replogle_k562_gwps'))
        for start in range(0,n,20000):
            stop=min(n,start+20000);halves[start:stop]=(rng.random(stop-start)<.5)
            rng.random(np.count_nonzero(labels[start:stop]=='non-targeting'))
        # Catch RNG/schema drift before using any scored rows.
        for t in targets+['non-targeting']:
            meta=atlas.targets.iloc[atlas.row[t]];rows=labels==t
            assert np.count_nonzero(rows&(halves==0))==meta.cells_a,t
            assert np.count_nonzero(rows&(halves==1))==meta.cells_b,t
        rng=np.random.default_rng(2026091101);ctrl_rows=labels=='non-targeting'
        v=np.flatnonzero(ctrl_rows&(halves==0));e=np.flatnonzero(ctrl_rows&(halves==1))
        visible=np.sort(rng.choice(v,min(6000,len(v)),replace=False))
        evalparts=[rng.choice(e,min(6000,len(e)),replace=False)]
        for t in targets:
            rows=np.flatnonzero((labels==t)&(halves==1));evalparts.append(rng.choice(rows,100,replace=False))
        evaluated=np.sort(np.concatenate(evalparts));assert not np.intersect1d(visible,evaluated).size
        measured=column(f['var'],'gene_name').astype(str)
        mapper=sp.csr_matrix((np.ones(sum(g in idx for g in measured)),([i for i,g in enumerate(measured) if g in idx],[idx[g] for g in measured if g in idx])),shape=(len(measured),len(genes)))
        x=f['X'];ptr=None if isinstance(x,h5py.Dataset) else x['indptr'][:];rowsets={'visible':visible,'evaluation':evaluated};thinning=None
        for role,rows in rowsets.items():
            blocks=[]
            for start in range(0,n,20000):
                a,b=np.searchsorted(rows,[start,min(n,start+20000)])
                if a==b:continue
                selected=rows[a:b]
                if ptr is None:
                    blocks.append(sp.csr_matrix(x[selected].astype(np.int32))@mapper)
                else:
                    lo=int(selected[0]);hi=int(selected[-1])+1;p0,p1=int(ptr[lo]),int(ptr[hi])
                    block=sp.csr_matrix((x['data'][p0:p1],x['indices'][p0:p1],ptr[lo:hi+1]-p0),shape=(hi-lo,len(measured)))
                    blocks.append(block[selected-lo]@mapper)
            counts=sp.vstack(blocks).tocsr().astype(np.int32)
            if thinning is None:thinning=min(1.,20000/np.median(np.asarray(counts.sum(1))))
            if thinning<1:counts.data=rng.binomial(counts.data,thinning).astype(np.int32);counts.eliminate_zeros()
            obs=pd.DataFrame({'target_gene':pd.Categorical(labels[rows]),'context':'K562','source_row':rows,'atlas_half':halves[rows]},index=['K562_'+str(r) for r in rows])
            a=ad.AnnData(counts,obs=obs,var=pd.DataFrame(index=genes));a.write_h5ad(out/f'{role}.h5ad')
            print('WROTE',role,a.shape,flush=True)
    identity=dict(source=file_identity(source),atlas=file_identity(DATA/'atlas/replogle_k562_gwps/complete.json'),code=file_identity(__file__))
    atomic_json(out/'manifest.json',dict(context='K562',targets=targets,n_targets=len(targets),cells_per_target=100,selection_half='A',scoring_half='B',control_overlap=0,thinning=thinning,split='Replayed atlas random halves; same experiment; distinct cells',identity=identity))
    complete(out/'complete.json',identity,[out/'manifest.json',out/'visible.h5ad',out/'evaluation.h5ad'])
    print('FIXTURE',out,flush=True);return out
if __name__=='__main__':build()
