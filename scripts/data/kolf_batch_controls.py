"""Matched KOLF batch references from the existing raw control reservoir.

The source's three guide libraries occupy different batches. Global controls
create reproducible batch signatures that can masquerade as target learning.
Keep disjoint NTC-guide references WITHIN each batch and record guide purity.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import h5py,numpy as np,pandas as pd,scipy.sparse as sp
from import_kolf_atlas import MetadataFile
from vcc26.challenge import axis
from vcc26.provenance import stable_seed,file_identity,atomic_json


def main():
 data=DATA_ROOT;root=data/'campaign/20261001';atlas=data/'atlas/kolf2026';m=np.load(atlas/'cell_metadata.npz');rows=m['control_rows'];counts=sp.load_npz(atlas/'controls.npz').astype('float64');genes=axis()
 with h5py.File(MetadataFile(),'r') as f:
  codes=f['obs/gRNA/codes'][:];guides=f['obs/gRNA/categories'].asstr()[:];bc=f['obs/batch/codes'][:];batches=f['obs/batch/categories'].asstr()[:];totals=f['obs/total_counts'][:]
  ntc=f['obs/gene_target/categories'].asstr()[:];tc=f['obs/gene_target/codes'][:]
  if not np.all(ntc[tc[rows]]=='NTC'):raise ValueError('Reservoir contains treated cells')
 split=np.array([stable_seed(20261001,'guide-ntc',str(g))%3 for g in guides]);guide_counts=np.bincount(codes*len(batches)+bc,minlength=len(guides)*len(batches)).reshape(len(guides),len(batches));guide_batch=guide_counts.argmax(1);purity=guide_counts.max(1)/np.maximum(guide_counts.sum(1),1)
 raw=np.empty((len(batches),3,len(genes)));cpm=np.empty_like(raw);n=np.zeros((len(batches),3),int)
 for b in range(len(batches)):
  for j in range(3):
   keep=(bc[rows]==b)&(split[codes[rows]]==j);n[b,j]=int(keep.sum())
   if n[b,j]<100:raise ValueError('Too few independently referenced controls')
   block=counts[keep];raw[b,j]=np.asarray(block.mean(0)).ravel();cpm[b,j]=np.asarray(block.multiply(1e6/totals[rows[keep],None]).mean(0)).ravel()
 np.savez_compressed(root/'kolf_batch_controls.npz',genes=genes.astype(str),batches=batches.astype(str),raw=raw,cpm=cpm,cells=n,guide_ids=guides.astype(str),guide_batch=guide_batch,guide_purity=purity)
 atomic_json(root/'kolf_batch_controls.json',dict(source=file_identity(atlas/'complete.json'),code=file_identity(__file__),cells=n.tolist(),batches=batches.tolist(),normalization='per-batch, disjoint control guide hash groups; raw mean counts and author-depth CPM',rows='fixed 20,000-control reservoir; no treated cells'))
 print('BATCH CONTROLS',batches.tolist(),n.tolist(),flush=True)
if __name__=='__main__':main()
