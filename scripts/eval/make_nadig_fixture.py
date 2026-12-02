"""Independent GEM-group controls and a metadata-selected Nadig validation panel."""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse,json
import anndata as ad
import h5py,numpy as np,pandas as pd,scipy.sparse as sp
from vcc26 import challenge
from vcc26.evalx.fixtures import split_rows
from vcc26.provenance import stable_seed,atomic_json,complete,file_identity
from pseudobulk_atlas import column

def build(line):
    data=DATA_ROOT;source=data/f'raw/nadig/GSE264667_{line}_raw_singlecell_01.h5ad';out=data/f'campaign/20260911/fixtures/{line}_100'
    if (out/'complete.json').exists():return out
    out.mkdir(parents=True,exist_ok=True)
    with h5py.File(source) as f:
        obs=pd.DataFrame({k:column(f['obs'],k) for k in ['gene','gem_group','cell_barcode']});obs.index=obs.cell_barcode.astype(str)
        visible,evalrows,split=split_rows(obs,pert_col='gene',batch_col='gem_group',seed=20260911)
        labels=obs.gene.astype(str).to_numpy();measured=column(f['var'],'gene_name').astype(str);axis=challenge.axis();axis=axis[np.isin(axis,measured)];idx={g:i for i,g in enumerate(axis)}
        mapper=sp.csr_matrix(([1]*sum(g in idx for g in measured),([i for i,g in enumerate(measured) if g in idx],[idx[g] for g in measured if g in idx])),shape=(len(measured),len(axis)))
        c=pd.Series(labels[evalrows]).value_counts();targets=[t for t in c.index if t!='non-targeting' and c[t]>=100 and t in idx];targets=sorted(sorted(targets,key=lambda t:stable_seed(20260911,line,t))[:128])
        rng=np.random.default_rng(20260911)
        visible=np.sort(rng.choice(visible,min(6000,len(visible)),replace=False))
        controls=evalrows[labels[evalrows]=='non-targeting'];chosen=[rng.choice(controls,min(6000,len(controls)),replace=False)]
        for t in targets:chosen.append(rng.choice(evalrows[labels[evalrows]==t],100,replace=False))
        real=np.sort(np.concatenate(chosen));depthfactor=None
        for role,rows in [('visible',visible),('evaluation',real)]:
            blocks=[]
            for start in range(0,len(rows),1000):
                blocks.append(sp.csr_matrix(f['X'][rows[start:start+1000]].astype(np.int32))@mapper)
            x=sp.vstack(blocks).tocsr().astype(np.int32)
            if depthfactor is None:depthfactor=min(1.,20000/np.median(np.asarray(x.sum(1))))
            if depthfactor<1:x.data=rng.binomial(x.data,depthfactor).astype(np.int32);x.eliminate_zeros()
            frame=obs.iloc[rows].copy();frame['target_gene']=pd.Categorical(frame.gene);frame['context']=line
            a=ad.AnnData(x,obs=frame);a.var_names=axis;a.write_h5ad(out/(role+'.h5ad'))
        identity=dict(source=file_identity(source),code=file_identity(__file__),seed=20260911)
        atomic_json(out/'manifest.json',dict(context=line,targets=targets,split=split,n_targets=len(targets),cells_per_target=100,thinning=depthfactor,control_overlap=0,identity=identity))
        complete(out/'complete.json',identity,[out/'manifest.json',out/'visible.h5ad',out/'evaluation.h5ad'])
        print('FIXTURE',out,len(targets),split,flush=True)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('line',choices=['jurkat','hepg2']);a=p.parse_args();build(a.line)
