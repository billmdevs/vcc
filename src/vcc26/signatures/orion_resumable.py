"""Resumable Orion extraction with vectorized ragged arrays and balanced controls.

Heavy stages run serially with evaluation. Every target chunk is committed before
moving on. A interrupted process can resume without restarting the entire corpus.
"""
from __future__ import annotations
import argparse
import gc
import glob
import json
import math
import time
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import pyarrow.parquet as pq
import scipy.sparse as sp
from vcc26.provenance import atomic_json, cache_valid, complete, digest, file_identity, stable_seed
from vcc26.signatures.extract_orion import ORION, SIG_DIR, token_map


def frame_to_csr(frame, lookup, n_genes):
    sizes = frame['gene_token_id'].list.len().to_numpy().astype(np.int64)
    values_sizes = frame['gene_expression'].list.len().to_numpy()
    if not np.array_equal(sizes, values_sizes):
        raise ValueError("Unequal Orion token/value list lengths")
    tokens = frame['gene_token_id'].explode(empty_as_null=False).to_numpy().astype(np.int64)
    values = frame['gene_expression'].explode(empty_as_null=False).to_numpy()
    if (tokens < 0).any() or (tokens >= len(lookup)).any() or (lookup[tokens] < 0).any():
        raise ValueError("Unmapped Orion gene token")
    if not np.isfinite(values).all() or (values < 0).any() or not np.equal(values,np.floor(values)).all():
        raise ValueError("Orion expression must be raw integer counts")
    ptr = np.concatenate(([0],np.cumsum(sizes)))
    result = sp.csr_matrix((values.astype(np.int32),lookup[tokens],ptr),shape=(len(frame),n_genes))
    result.sum_duplicates();result.sort_indices();result.eliminate_zeros()
    return result


def gather(files, targets, lookup, n_genes, *, control_quotas=None):
    mats, labels = [], []
    for f in files:
        frame=(pl.scan_parquet(f).filter(pl.col('gene_target').is_in(targets))
               .select('gene_token_id','gene_expression','gene_target').collect())
        if len(frame)==0:continue
        if control_quotas is not None:
            n=control_quotas[str(f)]
            if n==0:continue
            frame=frame.sample(n=n,shuffle=True,seed=stable_seed(20260909,'orion-control',Path(f).name)%(2**32))
        mats.append(frame_to_csr(frame,lookup,n_genes))
        labels.extend(frame['gene_target'].to_list())
        del frame
    if not mats:
        raise ValueError("No measured cells for requested Orion targets")
    return sp.vstack(mats,format='csr'),labels


def extract(line, *, chunk_targets=300, max_controls=18400, min_cells=20, targets_file=None):
    from cell_eval2.de_compute import compute_de
    from importlib.metadata import version
    files=sorted(glob.glob(str(ORION/'data'/f'{line}_Batch*.parquet')))
    if not files:raise FileNotFoundError(line)
    start=time.time()
    print(f'[{line}] hashing {len(files)} downloaded batch files',flush=True)
    source=[file_identity(f) for f in files]
    identity={'line':line,'sources':source,'chunk_targets':chunk_targets,'max_controls':max_controls,
              'min_cells':min_cells,'code':file_identity(__file__)['sha256'],
              'token_metadata':file_identity(ORION/'metadata/gene_metadata.parquet'),
              'scorer':version('cell-eval2'),
              'targets_file':file_identity(targets_file) if targets_file else None}
    root=SIG_DIR/'orion_resumable'/(line+'-'+digest(identity)[:16]);root.mkdir(parents=True,exist_ok=True)
    destination=SIG_DIR/f'xatlas_{line.lower()}.de.parquet'
    if cache_valid(root/'complete.json',identity):
        print(f'[{line}] complete signature cache valid',flush=True);return destination
    token_mapping,genes=token_map()
    # Orion annotates 21 symbols on two Ensembl ids each (4 of them on the challenge
    # axis: ELFN2, GOLGA8M, MKKS, SPATA13). The scored axis is keyed by symbol, so both
    # tokens are the same gene: send them to one column, which sums their counts, rather
    # than emitting two rows per (target, gene) for a later stage to silently pick between.
    genes,inverse=np.unique(genes,return_inverse=True)
    lookup=np.full(max(token_mapping)+1,-1,dtype=np.int32)
    for token,col in token_mapping.items():lookup[token]=inverse[col]
    census_parts=[]
    for f in files:
        c=pl.scan_parquet(f).group_by('gene_target').len().collect().with_columns(pl.lit(f).alias('file'))
        census_parts.append(c)
    census=pl.concat(census_parts);census.write_parquet(root/'census.parquet')
    totals=census.group_by('gene_target').agg(pl.col('len').sum())
    counts=dict(zip(totals['gene_target'],totals['len']))
    # Orion screens disagree on capitalization: HCT116 writes 'non-targeting',
    # HEK293T writes 'Non-Targeting'. Resolve case-insensitively, and require exactly
    # one match so a corpus with several control arms fails rather than picking one.
    candidates=[g for g in counts if g.lower().replace('_','-')=='non-targeting']
    if len(candidates)!=1:raise ValueError(f'Expected exactly one non-targeting control label, found {candidates}')
    control=candidates[0]
    targets=sorted(g for g,n in counts.items() if g!=control and n>=min_cells)
    available_targets=len(targets)
    if targets_file:
        wanted=set(json.loads(Path(targets_file).read_text()))
        targets=[t for t in targets if t in wanted]
        print(f'[{line}] targeted extraction: {len(targets)}/{len(wanted)} requested; {available_targets} total eligible',flush=True)
    if not targets:raise ValueError('No requested targets have usable measured cells')
    available={f:0 for f in files}
    for f,n in census.filter(pl.col('gene_target')==control).select('file','len').iter_rows():available[f]=n
    # Multivariate hypergeometric allocation samples all measured controls uniformly
    # without loading a biased prefix of batches or an unbounded control matrix.
    quota_rng=np.random.default_rng(20260909)
    remaining=min(max_controls,int(counts[control])); population=int(counts[control]);quotas={}
    for f in files:
        n=int(available[f])
        take=int(quota_rng.hypergeometric(n,population-n,remaining)) if population and remaining else 0
        quotas[f]=take;remaining-=take;population-=n
    print(f'[{line}] {len(targets)} targets; selecting {sum(quotas.values())} controls across batches',flush=True)
    ctrl_path=root/'controls.h5ad'
    if not cache_valid(root/'controls.complete.json',identity):
        x,labels=gather(files,[control],lookup,len(genes),control_quotas=quotas)
        ctrl=ad.AnnData(x.astype(np.float32));ctrl.var_names=genes;ctrl.obs['gene_target']=control
        ctrl.write_h5ad(ctrl_path)
        complete(root/'controls.complete.json',identity,[ctrl_path]);del x,ctrl;gc.collect()
    ctrl=ad.read_h5ad(ctrl_path)
    chunk_paths=[]
    for i in range(0,len(targets),chunk_targets):
        group=targets[i:i+chunk_targets]
        part=root/f'chunk_{i//chunk_targets:03}.parquet';chunk_paths.append(part)
        ci={'parent':digest(identity),'targets':group}
        marker=part.with_suffix('.complete.json')
        if cache_valid(marker,ci):continue
        before=time.time()
        x,labels=gather(files,group,lookup,len(genes))
        sample=ad.AnnData(x.astype(np.float32));sample.var_names=genes
        sample.obs['gene_target']=pd.Categorical(labels)
        de=compute_de(sample,backend='auto',groupby='gene_target',reference=ctrl,control_group=control,
                      mean_calc='arithmetic',epsilon=1e-9,input_type='counts',target_sum=1e6,
                      clip_value=None,filter_gene_min_cpm_cell=5.0,fdr_scope='per_pert',device='cuda')
        if 'feature' in de.columns:
            de=de.rename({'feature':'gene'})
        de=de.select('target','gene','log2_fold_change','p_value','p_adj').with_columns(
            (pl.col('p_adj')<.05).alias('sig'),pl.col('log2_fold_change').cast(pl.Float32))
        de.write_parquet(part,compression='zstd');complete(marker,ci,[part])
        print(f'[{line}] chunk {i//chunk_targets+1}/{math.ceil(len(targets)/chunk_targets)}; {len(group)} targets; {len(sample)} cells; {time.time()-before:.0f}s',flush=True)
        del x,sample,de;gc.collect()
    versioned=root/'signatures.parquet'
    tmp=root/'signatures.partial.parquet'
    with pq.ParquetWriter(tmp,pq.read_schema(chunk_paths[0]),compression='zstd') as writer:
        for part in chunk_paths:
            for batch in pq.ParquetFile(part).iter_batches(batch_size=100000):writer.write_batch(batch)
    tmp.replace(versioned)
    import os
    link=destination.with_suffix('.next.parquet')
    if link.exists():link.unlink()
    os.link(versioned,link)
    link.replace(destination)
    scope={'source_version':str(versioned),'scope':'requested_targets' if targets_file else 'full_corpus',
           'n_targets':len(targets),'available_targets':available_targets,'targets':targets,'identity':identity}
    atomic_json(destination.with_suffix('.scope.json'),scope)
    complete(root/'complete.json',identity,[versioned,root/'census.parquet'])
    print(f'[{line}] completed {len(targets)} targets in {time.time()-start:.0f}s -> {destination}',flush=True)
    return destination

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('line',choices=['HCT116','HEK293T']);p.add_argument('--chunk-targets',type=int,default=300)
    p.add_argument('--targets-file',help='JSON array of targets for an explicitly labelled pilot extraction')
    args=p.parse_args();extract(args.line,chunk_targets=args.chunk_targets,targets_file=args.targets_file)
