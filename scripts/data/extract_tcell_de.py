"""Extract authors' DESeq2 estimates and uncertainties for declared query targets."""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import json,h5py,numpy as np
from tcell_atlas import column
from vcc26 import challenge
from vcc26.provenance import atomic_json,file_identity,complete
DATA=DATA_ROOT;OUT=DATA/'campaign/20260911/tcell_de'
queries=set(challenge.panel())
for f in [DATA/'campaign/20260909/fixtures/H1-8b792aeda4504351/manifest.json',DATA/'campaign/20260910/fixtures/RPE1-dc546cf9f0f9a413/manifest.json',DATA/'campaign/20260911/fixtures/jurkat_100/manifest.json']:
 queries.update(json.loads(f.read_text())['targets'])
for ts in json.loads((DATA/'campaign/20260911/spectral/panels.json').read_text())['panels'].values():queries.update(ts)
queries=sorted(queries);OUT.mkdir(parents=True,exist_ok=True)
source=DATA/'raw/tcell_marson2025/GWCD4i.DE_stats.h5ad'
with h5py.File(source) as f:
 targets=column(f['obs'],'target_contrast_gene_name').astype(str);conditions=column(f['obs'],'culture_condition').astype(str);genes=column(f['var'],'gene_name').astype(str)
 if len(set(genes))!=len(genes):raise ValueError('Duplicated DE gene symbols')
 keep=np.isin(targets,queries);rows=np.flatnonzero(keep)
 arrays={}
 for layer in ['log_fc','lfcSE','adj_p_value']:
  data=f['layers/'+layer];parts=[]
  for start in range(0,len(targets),512):
   end=min(start+512,len(targets))
   if keep[start:end].any():parts.append(data[start:end][keep[start:end]].astype(np.float32))
  arrays[layer]=np.concatenate(parts)
  print('read',layer,arrays[layer].shape,flush=True)
 for condition in sorted(set(conditions)):
  mask=conditions[rows]==condition;dest=OUT/(condition+'.npz')
  np.savez(dest,targets=targets[rows][mask],genes=genes,lfc=arrays['log_fc'][mask],se=arrays['lfcSE'][mask],p_adj=arrays['adj_p_value'][mask])
  complete(dest.with_suffix('.complete.json'),dict(source=file_identity(source),code=file_identity(__file__),queries=queries,condition=condition),[dest])
  print(condition,'targets',int(mask.sum()),'challenge',int(np.isin(targets[rows][mask],challenge.panel()).sum()),flush=True)
