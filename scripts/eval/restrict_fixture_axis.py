"""Derive an immutable fixture using the available official challenge gene axis."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse,json
import anndata as ad
import pandas as pd
from vcc26.provenance import atomic_json,complete,digest,file_identity
p=argparse.ArgumentParser();p.add_argument('fixture');args=p.parse_args();source=Path(args.fixture)
gene_file=DATA_ROOT/'challenge2026/gene_names.csv';genes=pd.read_csv(gene_file).iloc[:,0].astype(str).tolist()
identity={'source':file_identity(source/'complete.json'),'official_axis':file_identity(gene_file),'code':file_identity(__file__)}
root=source.parent/(source.name+'-panel-'+digest(identity)[:8]);root.mkdir(parents=True,exist_ok=True)
meta=json.loads((source/'manifest.json').read_text());available=None
for role in ['visible','evaluation']:
 a=ad.read_h5ad(source/f'{role}.h5ad')
 if available is None:available=[g for g in genes if g in a.var_names]
 targets=[t for t in meta['targets'] if t in available]
 keep=a.obs.target_gene.astype(str).isin(['non-targeting',*targets]).to_numpy()
 a=a[keep,available].copy();a.X.sum_duplicates();a.X.sort_indices();a.write_h5ad(root/f'{role}.h5ad')
meta.update(identity=identity,targets=targets,n_targets=len(targets),n_genes=len(available),
            available_official_genes=len(available),missing_official_genes=sorted(set(genes)-set(available)),
            parent_fixture=str(source))
atomic_json(root/'manifest.json',meta);complete(root/'complete.json',identity,[root/'visible.h5ad',root/'evaluation.h5ad',root/'manifest.json'])
print(root,flush=True);print('Targets',len(targets),'genes',len(available),'missing',len(meta['missing_official_genes']),flush=True)
