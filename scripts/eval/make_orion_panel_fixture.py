"""Full-gene Orion fixture on the actual challenge target panel.

Targets are chosen solely by metadata coverage, before expression is read. Whole
GEM batches split visible controls from evaluation cells. Priority reservoirs are
uniform over eligible cells; the measured gene axis is never reduced to Replogle.
"""
from vcc26.paths import DATA_ROOT
import argparse,json,time
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp
from vcc26.challenge import axis,panel
from vcc26.provenance import stable_seed,file_identity,complete,atomic_json
from vcc26.signatures.extract_orion import ORION,token_map
from vcc26.signatures.orion_resumable import frame_to_csr


def main(args):
    root=args.out;root.mkdir(parents=True,exist_ok=True)
    if (root/'complete.json').exists():print('Already complete',root,flush=True);return
    began=time.time();rng=np.random.default_rng(20261001)
    files=sorted((ORION/'data').glob(f'{args.line}_Batch*.parquet'))
    census_path=DATA_ROOT/'campaign/20260911/design_audit/orion_census.parquet'
    census=pl.read_parquet(census_path).filter(pl.col('line')==args.line)
    visible_batches={p.stem for p in files if stable_seed(20261001,'orion-panel-batch',p.stem)%5==0}
    available=census.filter(~pl.col('sample').is_in(sorted(visible_batches))).group_by('gene_target').agg(pl.col('cells').sum())
    targets=sorted(t for t,n in available.select('gene_target','cells').iter_rows() if t in set(panel()) and n>=args.cells)
    measured=np.load(DATA_ROOT/f'atlas/orion_{args.line.lower()}/measured.npy');genes=axis()[measured]
    token_mapping,all_genes=token_map();all_genes,inverse=np.unique(all_genes,return_inverse=True)
    lookup=np.full(max(token_mapping)+1,-1,dtype='int32')
    for token,col in token_mapping.items():lookup[token]=inverse[col]
    cols=np.searchsorted(all_genes,genes)
    if not np.array_equal(all_genes[cols],genes):raise ValueError('Gene axis mismatch')
    print('PANEL',len(targets),'genes',len(genes),'visible_batches',len(visible_batches),'total_batches',len(files),flush=True)
    atomic_json(root/'selection.json',dict(targets=targets,visible_batches=sorted(visible_batches),cells=args.cells,rule='challenge membership and evaluation batch cell census only',seed=20261001))
    reservoirs={};seen={};identities=[]
    for i,path in enumerate(files):
        isvisible=path.stem in visible_batches
        filt=pl.col('gene_target').str.to_lowercase()=='non-targeting'
        if not isvisible:filt=filt|pl.col('gene_target').is_in(targets)
        frame=pl.scan_parquet(path).with_row_index('source_row').filter(filt).select('source_row','gene_token_id','gene_expression','gene_target').collect()
        if len(frame):
            x=frame_to_csr(frame,lookup,len(all_genes))[:,cols].tocsr();labels=frame['gene_target'].to_numpy().astype(str)
            ids=np.array([path.stem+':'+str(j) for j in frame['source_row'].to_numpy()]);priority=rng.random(len(frame))
            for label in np.unique(labels):
                control=label.lower()=='non-targeting';key=('visible_control' if isvisible else 'evaluation_control') if control else label
                limit=6000 if control else args.cells;rows=np.flatnonzero(labels==label);seen[key]=seen.get(key,0)+len(rows)
                matrix=x[rows];keys=priority[rows];cell_ids=ids[rows]
                if key in reservoirs:
                    previous=reservoirs[key];matrix=sp.vstack([previous[0],matrix],format='csr');keys=np.r_[previous[1],keys];cell_ids=np.r_[previous[2],cell_ids]
                keep=np.argsort(keys)[:limit];reservoirs[key]=(matrix[keep],keys[keep],cell_ids[keep])
        identities.append(file_identity(path))
        if (i+1)%20==0:print('BATCH',i+1,len(files),'seconds',round(time.time()-began),flush=True)
    for t in targets:
        if t not in reservoirs or reservoirs[t][0].shape[0]!=args.cells:raise ValueError('Census did not match collected target cells')
    visible=reservoirs['visible_control'][0];depth=min(1.,20000/float(np.median(np.asarray(visible.sum(1)).ravel())))
    allids={}
    for role,keys in [('visible',['visible_control']),('evaluation',['evaluation_control']+targets)]:
        x=sp.vstack([reservoirs[k][0] for k in keys],format='csr').astype('int32');ids=np.concatenate([reservoirs[k][2] for k in keys])
        labels=np.concatenate([np.repeat('non-targeting' if k.endswith('_control') else k,reservoirs[k][0].shape[0]) for k in keys])
        if depth<1:x.data=rng.binomial(x.data,depth).astype('int32');x.eliminate_zeros()
        x.sum_duplicates();x.sort_indices()
        if not x.has_canonical_format:raise ValueError('Noncanonical sparse counts')
        if np.any(np.asarray(x.sum(1)).ravel()==0):raise ValueError('Zero depth cell after thinning')
        a=ad.AnnData(x,obs=pd.DataFrame({'target_gene':pd.Categorical(labels),'context':args.line},index=ids));a.var_names=genes
        a.write_h5ad(root/f'{role}.h5ad');allids[role]=set(ids)
    if allids['visible']&allids['evaluation']:raise ValueError('Overlapping control/evaluation cells')
    identity=dict(sources=identities,code=file_identity(__file__),census=file_identity(census_path),seed=20261001)
    atomic_json(root/'manifest.json',dict(context=args.line,targets=targets,n_targets=len(targets),cells_per_target=args.cells,thinning=depth,split='GEM batch hash 20% visible controls / 80% evaluation',control_overlap=0,identity=identity))
    complete(root/'complete.json',identity,[root/'manifest.json',root/'selection.json',root/'visible.h5ad',root/'evaluation.h5ad'])
    print('COMPLETE',root,'targets',len(targets),'seconds',round(time.time()-began),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--line',default='HEK293T',choices=['HEK293T','HCT116']);p.add_argument('--cells',type=int,default=100);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
