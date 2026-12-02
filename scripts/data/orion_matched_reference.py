"""Targeted auxiliary Orion means with global versus GEM-batch-matched controls.

Both arms use identical measured cells, gene coverage and count transformations.
Only the control mixture differs. No DE significance or scorer parity is claimed.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import gc
import json
import numpy as np
import polars as pl
import scipy.sparse as sp
from vcc26.signatures.extract_orion import ORION, token_map
from vcc26.signatures.orion_resumable import frame_to_csr
from vcc26.provenance import atomic_json, cache_valid, complete, digest, file_identity


def build(target_file, work, line='HCT116'):
    target_file=Path(target_file);work=Path(work);targets=np.array(sorted(set(json.loads(target_file.read_text()))))
    files=sorted((ORION/'data').glob(f'{line}_Batch*.parquet'))
    signature=DATA_ROOT/f'signatures/xatlas_{line.lower()}.de.parquet'
    print(f'[matched] fingerprinting {len(files)} batches for {len(targets)} requested targets',flush=True)
    identity={'sources':[file_identity(f) for f in files],'targets':file_identity(target_file),
              'source_gene_coverage':file_identity(signature),'code':file_identity(__file__),
              'reader':file_identity(Path(frame_to_csr.__code__.co_filename)),
              'metadata':file_identity(ORION/'metadata/gene_metadata.parquet'),
              'line':line,'transform':'arithmetic per-cell CPM; log2 ratio with epsilon=1e-9',
              'controls':'all measured non-targeting cells; target-specific GEM-batch count weights',
              'min_target_cells':20,'prior_cells':0,'scoring_parity':False}
    root=work/'matched_reference'/(line+'-'+digest(identity)[:16]);root.mkdir(parents=True,exist_ok=True)
    if cache_valid(root/'complete.json',identity):return root
    token_mapping,all_genes=token_map();all_genes,inverse=np.unique(all_genes,return_inverse=True)
    lookup=np.full(max(token_mapping)+1,-1,dtype=np.int32)
    for token,col in token_mapping.items():lookup[token]=inverse[col]
    # Keep exactly the source's measured downstream gene coverage; normalize using
    # every measured gene first so truncating coverage cannot change cell depths.
    genes=pl.scan_parquet(signature).select('gene').unique().sort('gene').collect()['gene'].to_numpy().astype(str)
    keep=np.searchsorted(all_genes,genes)
    if not np.array_equal(all_genes[keep],genes):raise ValueError('Source gene coverage does not match token metadata')
    counts=np.zeros(len(targets),np.int64);sums=np.zeros((len(targets),len(genes)))
    expected=np.zeros_like(sums);control_sum=np.zeros(len(genes));n_controls=0
    census=[]
    for batch_index,path in enumerate(files):
        part=root/'batches'/(path.stem+'.npz');marker=part.with_suffix('.complete.json')
        part_id={'parent':digest(identity),'batch':path.name}
        if not cache_valid(marker,part_id):
            frame=(pl.scan_parquet(path)
                .filter(pl.col('gene_target').is_in(targets.tolist()) | (pl.col('gene_target').str.to_lowercase()=='non-targeting'))
                .select('gene_token_id','gene_expression','gene_target','sample').collect())
            samples=frame['sample'].unique().to_list()
            if samples!=[path.stem]:raise ValueError(f'File is not one documented GEM batch: {samples}')
            x=frame_to_csr(frame,lookup,len(all_genes));depth=np.asarray(x.sum(axis=1)).ravel()
            if np.any(depth<=0):raise ValueError('Zero-depth source cells')
            cpm=x.multiply(1e6/depth[:,None]).tocsr()[:,keep]
            labels=frame['gene_target'].to_numpy().astype(str);control=np.char.lower(labels)=='non-targeting'
            nc=int(control.sum())
            if nc==0:raise ValueError(f'No measured controls in batch {path.name}')
            rows=np.flatnonzero(~control);codes=np.searchsorted(targets,labels[rows])
            if not np.array_equal(targets[codes],labels[rows]):raise ValueError('Unexpected source target')
            group=sp.csr_matrix((np.ones(len(rows)),(codes,np.arange(len(rows)))),shape=(len(targets),len(rows)))
            ns=np.asarray(group.sum(axis=1)).ravel().astype(np.int64);aggregate=(group@cpm[rows]).toarray()
            cs=np.asarray(cpm[control].sum(axis=0)).ravel()
            part.parent.mkdir(parents=True,exist_ok=True)
            np.savez_compressed(part,counts=ns,sums=aggregate,control_sum=cs,n_controls=nc)
            complete(marker,part_id,[part]);del frame,x,cpm,group,aggregate;gc.collect()
        with np.load(part) as a:
            ns=a['counts'];nc=int(a['n_controls']);cs=a['control_sum']
            counts+=ns;sums+=a['sums'];expected+=ns[:,None]*(cs/nc)[None,:]
            control_sum+=cs;n_controls+=nc;census.append({'batch':path.stem,'n_controls':nc,'n_targets_cells':int(ns.sum())})
        if (batch_index+1)%10==0:print(f'[matched] {batch_index+1}/{len(files)} batches; {int(counts.sum())} target cells',flush=True)
    selected=counts>=20;nt=counts[selected];observed=sums[selected]/nt[:,None]
    matched=expected[selected]/nt[:,None];global_mean=control_sum/n_controls
    outputs=[]
    for kind,reference in [('global',global_mean),('matched',matched)]:
        lfc=np.log2((observed+1e-9)/(reference+1e-9)).astype(np.float32)
        frames=[pl.DataFrame({'target':[t]*len(genes),'gene':genes,'log2_fold_change':lfc[i],
                 'p_adj':np.full(len(genes),np.nan),'sig':np.zeros(len(genes),bool)}) for i,t in enumerate(targets[selected])]
        destination=root/f'{kind}.de.parquet';pl.concat(frames).write_parquet(destination,compression='zstd');outputs.append(destination)
        scope={'identity':identity,'kind':kind,'n_controls':n_controls,'targets':targets[selected].tolist(),
               'n_targets':int(selected.sum()),'n_genes':len(genes),'n_cells':nt.tolist(),
               'normalization':'CPM over complete raw gene axis before coverage filtering',
               'scope':'targeted auxiliary reference, no inferred p-values or significance'}
        atomic_json(destination.with_suffix('.scope.json'),scope);outputs.append(destination.with_suffix('.scope.json'))
    atomic_json(root/'batch_census.json',census);outputs.append(root/'batch_census.json')
    complete(root/'complete.json',identity,outputs)
    print(f'[matched] complete {selected.sum()} targets, {n_controls} controls: {root}',flush=True)
    return root


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--targets',required=True,type=Path);p.add_argument('--work',required=True,type=Path)
    a=p.parse_args();print(build(a.targets,a.work),flush=True)
