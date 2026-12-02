"""Independent-batch Orion fixture on genuine measured perturbation cells."""
from __future__ import annotations
from vcc26.paths import DATA_ROOT
import argparse
import gc
import glob
import json
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp
from vcc26.signatures.extract_orion import ORION, token_map
from vcc26.signatures.orion_resumable import gather, frame_to_csr
from vcc26.provenance import atomic_json, cache_valid, complete, digest, file_identity, stable_seed


def quotas(files, counts, maximum, seed):
    sizes=np.array([counts.get(f,0) for f in files],dtype=np.int64)
    population=int(sizes.sum());remaining=min(population,maximum)
    rng=np.random.default_rng(seed);result={}
    for f,n in zip(files,sizes):
        n=int(n)
        take=int(rng.hypergeometric(n,population-n,remaining)) if population and remaining else 0
        result[f]=take;remaining-=take;population-=n
    return result


def build(line='HEK293T',work=DATA_ROOT/'campaign/20260909',n_targets=64,seed=20260909,min_target_cpm=0.,cells_per_target=400):
    files=sorted(glob.glob(str(ORION/'data'/f'{line}_Batch*.parquet')))
    print(f'[{line} fixture] fingerprinting {len(files)} source batches',flush=True)
    identity={'sources':[file_identity(f) for f in files], 'line':line,'n_targets':n_targets,
              'seed':seed,'min_target_cpm':min_target_cpm,'cells_per_target':cells_per_target,'code':file_identity(__file__)['sha256'],
              'reader_code':file_identity(Path(__file__).parents[1]/'signatures/orion_resumable.py')['sha256'],
              'genes':file_identity(ORION/'metadata/gene_metadata.parquet')}
    root=Path(work)/'fixtures'/(line+'-'+digest(identity)[:16]);root.mkdir(parents=True,exist_ok=True)
    if cache_valid(root/'complete.json',identity):return root
    permutation=np.random.default_rng(seed).permutation(len(files))
    visible_files=sorted(files[i] for i in permutation[:len(files)//2])
    eval_files=sorted(files[i] for i in permutation[len(files)//2:])
    censuses=[]
    for f in files:
        censuses.append(pl.scan_parquet(f).group_by('gene_target').len().collect().with_columns(pl.lit(f).alias('file')))
    census=pl.concat(censuses)
    counts=census.filter(pl.col('file').is_in(eval_files)).group_by('gene_target').agg(pl.col('len').sum())
    token_mapping,genes=token_map()
    genes,inverse=np.unique(genes,return_inverse=True)
    gene_set=set(genes)
    controls=[g for g in census['gene_target'].unique().to_list() if g.lower().replace('_','-')=='non-targeting']
    if len(controls)!=1:raise ValueError(f'Expected one control arm: {controls}')
    control=controls[0]
    eligible=[t for t,n in counts.iter_rows() if n>=cells_per_target and t!=control and t in gene_set]
    lookup=np.full(max(token_mapping)+1,-1,dtype=np.int32)
    for token,column in token_mapping.items():lookup[token]=inverse[column]
    ctrlcounts={f:n for f,n in census.filter(pl.col('gene_target')==control).select('file','len').iter_rows()}
    visible_quota=quotas(visible_files,ctrlcounts,18400,seed)
    real_quota=quotas(eval_files,ctrlcounts,18400,seed+1)
    visible_x,_=gather(visible_files,[control],lookup,len(genes),control_quotas=visible_quota)
    visible_depth=np.asarray(visible_x.sum(axis=1)).ravel()
    visible_cpm=np.asarray(visible_x.multiply(1e6/visible_depth[:,None]).mean(axis=0)).ravel()
    expressed={g for g,c in zip(genes,visible_cpm) if c>=min_target_cpm}
    eligible=[t for t in eligible if t in expressed]
    # Prespecified observable expression filter; no perturbed outcomes are read.
    targets=sorted(sorted(eligible,key=lambda t:stable_seed(seed,line,'panel',t))[:n_targets])
    if len(targets)<3:raise ValueError('Insufficient expressed targets with measured cells')

    real_ctrl,_=gather(eval_files,[control],lookup,len(genes),control_quotas=real_quota)
    # Select genuine measured cells; never duplicate rows to meet a requested size.
    selected={}
    for target in targets:
        c={f:n for f,n in census.filter(pl.col('gene_target')==target).select('file','len').iter_rows()}
        selected[target]=quotas(eval_files,c,cells_per_target,stable_seed(seed,line,target))
    mats=[real_ctrl];labels=['non-targeting']*real_ctrl.shape[0]
    for i,f in enumerate(eval_files):
        frame=(pl.scan_parquet(f).filter(pl.col('gene_target').is_in(targets))
               .select('gene_token_id','gene_expression','gene_target').collect())
        for target in targets:
            n=selected[target][f]
            if not n:continue
            sample=(frame.filter(pl.col('gene_target')==target)
                    .sample(n=n,shuffle=True,seed=stable_seed(seed,line,target,Path(f).name)%(2**32)))
            mats.append(frame_to_csr(sample,lookup,len(genes)));labels.extend([target]*n)
        if (i+1)%20==0:print(f'[{line} fixture] collected {i+1}/{len(eval_files)} evaluation batches',flush=True)
    real_x=sp.vstack(mats,format='csr');del mats,real_ctrl;gc.collect()
    depth=np.asarray(visible_x.sum(axis=1)).ravel();thinning=min(1.,20000/float(np.median(depth)))
    for role,x,lab in [('visible',visible_x,['non-targeting']*visible_x.shape[0]),('evaluation',real_x,labels)]:
        rng=np.random.default_rng(stable_seed(seed,line,'thinning',role))
        x.data=rng.binomial(x.data,thinning).astype(np.int32);x.eliminate_zeros()
        obs=pd.DataFrame({'target_gene':pd.Categorical(lab),'context':line},index=[role+'_'+str(i) for i in range(x.shape[0])])
        data=ad.AnnData(x,obs=obs);data.var_names=genes;data.write_h5ad(root/(role+'.h5ad'))
    atomic_json(root/'manifest.json',{'identity':identity,'context':line,'targets':targets,
               'n_targets':len(targets),'n_genes':len(genes),'cells_per_target':cells_per_target,
               'n_visible_controls':visible_x.shape[0],'n_scoring_controls':sum(real_quota.values()),
               'split':{'mode':'held_out_batch','visible_batches':[Path(f).name for f in visible_files],
                        'evaluation_batches':[Path(f).name for f in eval_files]},
               'control_overlap':0,'thinning_from_visible_only':thinning,
               'eligible_targets_in_eval_batches':len(eligible)})
    complete(root/'complete.json',identity,[root/'visible.h5ad',root/'evaluation.h5ad',root/'manifest.json'])
    print(f'[{line} fixture] complete: {len(targets)} targets, separate batch sets',flush=True)
    return root

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--line',default='HEK293T');p.add_argument('--work',type=Path,default=DATA_ROOT/'campaign/20260909');p.add_argument('--n-targets',type=int,default=64);p.add_argument('--min-target-cpm',type=float,default=0.);p.add_argument('--cells-per-target',type=int,default=400)
    a=p.parse_args();print(build(a.line,a.work,a.n_targets,min_target_cpm=a.min_target_cpm,cells_per_target=a.cells_per_target))
