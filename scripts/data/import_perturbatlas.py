"""Compact author-provided bulk RNA-seq DE into a full-axis source library.

Only manually annotated single-target human KD/KO comparisons are retained.
No significance filtering, overexpression reversal, or inferred cell-line labels.
Ambiguous Ensembl-to-symbol mappings are excluded rather than overwritten.
"""
from vcc26.paths import DATA_ROOT
import argparse,json,time
from pathlib import Path
import numpy as np,pandas as pd
from vcc26.challenge import axis
from vcc26.provenance import complete,file_identity,atomic_json


def main(a):
 a.out.mkdir(parents=True,exist_ok=True)
 if (a.out/'complete.json').exists():print('Already complete',flush=True);return
 started=time.time();root=DATA_ROOT;source=root/'raw/perturbatlas/Homo_sapiens_degs.csv.xz';genes=axis();gi={g:i for i,g in enumerate(genes)}
 meta=pd.read_csv(root/'raw/perturbatlas/meta.csv.gz');meta=meta[meta.scientific_name.eq('Homo sapiens')&meta.condition.isin(['KD','KO'])&meta.properly&meta.pert_gene.notna()].copy().reset_index(drop=True)
 if meta.perturb_id.duplicated().any():raise ValueError('Duplicate comparison ids')
 row={v:i for i,v in enumerate(meta.perturb_id)};ann=pd.read_csv(root/'raw/annotation/ensembl110_genes.tsv',sep='\t');ann=ann.drop_duplicates('gene_id');ambiguous=set(ann.loc[ann.gene_name.duplicated(False),'gene_name'])
 gm={r.gene_id:gi[r.gene_name] for r in ann.itertuples() if r.gene_name in gi and r.gene_name not in ambiguous}
 shape=(len(meta),len(genes));lfc=np.lib.format.open_memmap(a.out/'lfc.npy',mode='w+',dtype='float32',shape=shape);se=np.lib.format.open_memmap(a.out/'se.npy',mode='w+',dtype='float32',shape=shape);lfc[:]=np.nan;se[:]=np.nan
 count=0;kept=0
 cols=['perturb_id','gene','log2FoldChange','lfcSE']
 for d in pd.read_csv(source,usecols=cols,chunksize=500000,dtype={'log2FoldChange':'float32','lfcSE':'float32'}):
  count+=len(d);rr=d.perturb_id.map(row);cc=d.gene.str.split('.').str[0].map(gm);good=rr.notna()&cc.notna()&np.isfinite(d.log2FoldChange)&np.isfinite(d.lfcSE)&d.lfcSE.gt(0)
  r=rr[good].to_numpy(dtype='int32');c=cc[good].to_numpy(dtype='int32')
  if np.isfinite(lfc[r,c]).any():raise ValueError('Repeated source comparison/gene')
  lfc[r,c]=d.loc[good,'log2FoldChange'];se[r,c]=d.loc[good,'lfcSE'];kept+=int(good.sum())
  if count%5000000==0:print('ROWS',count,'kept',kept,'seconds',round(time.time()-started),flush=True)
 lfc.flush();se.flush();meta.drop(columns=['description']).to_csv(a.out/'metadata.csv',index=False);np.save(a.out/'genes.npy',genes.astype(str))
 identity=dict(source=file_identity(source),metadata=file_identity(root/'raw/perturbatlas/meta.csv.gz'),annotation=file_identity(root/'raw/annotation/ensembl110_genes.tsv'),code=file_identity(__file__),ambiguous_symbols_excluded=sorted(ambiguous&set(genes)))
 complete(a.out/'complete.json',identity,[a.out/n for n in ['lfc.npy','se.npy','metadata.csv','genes.npy']],source_rows=count,stored=kept,comparisons=len(meta),targets=int(meta.pert_gene.nunique()),seconds=time.time()-started)
 print('COMPLETE',len(meta),kept,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=DATA_ROOT/'corpora/perturbatlas');main(p.parse_args())
