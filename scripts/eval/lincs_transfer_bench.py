"""Test public consensus RNAi signatures on measured L1000 landmark genes.
The data are standardized responses, not counts or LFCs. RNAi and CRISPRko
are kept distinct. No landmark-imputed genes are treated as measurements.
"""
from vcc26.paths import DATA_ROOT
import argparse,json
from pathlib import Path
import h5py,numpy as np,pandas as pd
from vcc26.atlas import Screen,profile
from vcc26.challenge import axis,panel
from vcc26.bench import pds

root=DATA_ROOT/'raw/lincs_gse106127'
def main(args):
 args.out.mkdir(parents=True,exist_ok=True);records=[]
 meta=pd.read_csv(root/'GSE106127_CGS_PRIME_meta.txt.gz',sep='\t').set_index('sig_id')
 genes_meta=pd.read_csv(root/'GSE106127_gene_info.txt.gz',sep='\t').set_index('pr_gene_id').pr_gene_symbol
 with h5py.File(root/'GSE106127_CGS_PRIME_n33839x978.gctx') as f:
  ids=f['0/META/COL/id'].asstr()[:];geneids=f['0/META/ROW/id'].asstr()[:];matrix=f['0/DATA/0/matrix'][:]
 m=meta.loc[ids];names=np.array([genes_meta[int(i)] for i in geneids]);allgenes=axis();lookup={g:i for i,g in enumerate(allgenes)}
 landmark=np.array([g in lookup for g in names]);names=names[landmark];matrix=matrix[:,landmark]
 good=m.pert_type.to_numpy()=='trt_sh.cgs';mr=m.iloc[np.flatnonzero(good)];x=matrix[good]
 # A context-averaged reference is a useful modality test before fitting models.
 pooled=pd.DataFrame(x,index=mr.pert_iname).groupby(level=0).mean();source={t:pooled.loc[t].to_numpy() for t in pooled.index}
 with np.load(DATA_ROOT/'submissions/20260929_cap_grade/effects/A.npz') as a:
  actual_panel=set(a['targets'].astype(str))
 for held in ['orion_hek293t','orion_hct116','replogle_k562_gwps','nadig_hepg2','vcc2025_h1']:
  h=Screen.load(held);gs=np.array([lookup[g] for g in names]);measured=h.measured[gs];gn=names[measured];gs=gs[measured]
  ts=[t for t in sorted(h.row) if t in source and t!='non-targeting' and h.cells[t]>=100]
  if held.startswith('orion') or held=='replogle_k562_gwps':ts=[t for t in ts if t in actual_panel]
  else:ts=ts[:300]
  hs=h.halves(ts,gs);c=h.control_halves(gs);truth=profile(hs.sum(0))-profile(c.sum(0));xx=np.stack([source[t][measured] for t in ts])
  for tag,pred in [('pooled_rnai',xx)]:
   mask=np.isin(gn,ts);raw=pds(pred,truth,mask)
   own=np.array([dict(zip(gn,range(len(gn)))).get(t,-1) for t in ts]);rows=np.flatnonzero(own>=0);pred=pred.copy();truth=truth.copy();pred[rows,own[rows]]=truth[rows,own[rows]]=0
   cos=float(np.sum(pred*truth)/np.sqrt(np.sum(pred**2)*np.sum(truth**2)))
   rec=dict(held=held,tag=tag,targets=len(ts),landmarks=len(gn),pds=raw,observed_cosine=cos);records.append(rec);print(json.dumps(rec),flush=True)
  if held=='nadig_hepg2':
   sub=mr.cell_id.to_numpy()=='HEPG2';matched=pd.DataFrame(x[sub],index=mr.loc[sub,'pert_iname']).groupby(level=0).mean();keep=[i for i,t in enumerate(ts) if t in matched.index];tt=[ts[i] for i in keep];pred=matched.loc[tt].to_numpy()[:,measured]
   rec=dict(held=held,tag='matched_hepg2_rnai',targets=len(tt),landmarks=len(gn),pds=pds(pred,truth[keep],np.isin(gn,tt)));records.append(rec);print(json.dumps(rec),flush=True)
 (args.out/'results.json').write_text(json.dumps(records,indent=2))
 np.savez_compressed(args.out/'pooled_landmarks.npz',targets=pooled.index.to_numpy().astype(str),genes=names.astype(str),z=pooled.to_numpy().astype('float32'))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);main(p.parse_args())
