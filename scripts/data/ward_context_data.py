"""Build guide-independent, artifact-filtered data from the linked Ward study.

These are Cas9 knockouts and olfactory receptor cutting controls, not CRISPRi
or challenge truth. No challenge target is measured in this study. The value
is supervised context variation; source measurements must not be pasted into
competition predictions. Counts are checked against the independent KO table.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import json
import numpy as np
import pandas as pd
from vcc26.challenge import axis,panel
from vcc26.provenance import file_identity,atomic_json

DATA=DATA_ROOT

def main(out=None):
    root=DATA/'corpora/ward2026';out=out or DATA/'campaign/20261001_blog_review/ward';out.mkdir(parents=True,exist_ok=True)
    genes=axis().astype(str);cells=pd.read_csv(root/'processed/all_cells_table.csv')
    good=cells.pass_qc & ~cells.arm_trunc & ~cells.arm_gain
    cells=cells[good].copy();lookup=cells.groupby(['cell_line','assigned_grna']).agg(target=('assigned_ko','first'),cells=('barcode','size'),control=('control_guide','first'),umis=('response_n_umis','sum'))
    g=pd.read_csv(root/'processed/pseudobulk_sum_by_grna.csv',header=[0,1],index_col=0).fillna(0)
    if g.index.duplicated().any() or g.columns.duplicated().any():raise ValueError('Duplicate count axis')
    # All-gene library sizes for verification; restrict and renormalize afterward.
    total=g.sum(0);matched=lookup.reindex(g.columns)
    if matched.isna().any().any():raise ValueError('Missing guide metadata')
    assert np.max(np.abs(total.to_numpy()-matched.umis.to_numpy()))==0
    ko=pd.read_csv(root/'processed/pseudobulk_sum_by_ko.csv',header=[0,1],index_col=0).fillna(0)
    max_error=0
    for (ctx,t),part in matched.groupby([matched.index.get_level_values(0),'target']):
        expected=ko[(ctx,t)].reindex(g.index).fillna(0).to_numpy()
        got=g[part.index].sum(1).to_numpy();max_error=max(max_error,float(np.abs(got-expected).max()))
    assert max_error==0
    measured=np.isin(genes,g.index);counts=g.reindex(genes).fillna(0).to_numpy(dtype=np.float64).T
    if np.min(counts)<0 or not np.isfinite(counts).all():raise ValueError('Bad counts')
    contexts=np.array(sorted(set(g.columns.get_level_values(0))))
    targets=np.array(sorted(set(matched[~matched.control].target)))
    pooled=np.zeros((len(contexts),len(targets),len(genes)),dtype=np.float32)
    guide=np.zeros((len(contexts),len(targets),2,len(genes)),dtype=np.float32)
    control=np.zeros((len(contexts),2,len(genes)),dtype=np.float64)
    n=np.zeros((len(contexts),len(targets),2),dtype=np.int32);cn=np.zeros((len(contexts),2),dtype=np.int32)
    for c,ctx in enumerate(contexts):
        tab=matched[matched.index.get_level_values(0)==ctx]
        # Partition by entire cutting-control TARGET, not cells sharing one guide.
        ct=sorted(tab[tab.control].target.unique());halves=[set(ct[::2]),set(ct[1::2])]
        for h in range(2):
            rows=np.flatnonzero((matched.index.get_level_values(0)==ctx)&matched.target.isin(halves[h]))
            control[c,h]=counts[rows].sum(0);cn[c,h]=int(matched.iloc[rows].cells.sum())
        assert (control[c].sum(1)>0).all()
        for i,t in enumerate(targets):
            rows=np.flatnonzero((matched.index.get_level_values(0)==ctx)&matched.target.eq(t))
            rows=sorted(rows,key=lambda r:str(matched.index[r][1]))
            if len(rows)>2:raise ValueError('More than two independent constructs')
            for h,r in enumerate(rows):guide[c,i,h]=counts[r];n[c,i,h]=int(matched.iloc[r].cells)
            pooled[c,i]=counts[rows].sum(0)
    np.savez_compressed(out/'counts.npz',contexts=contexts,targets=targets,genes=genes,measured=measured,guide=guide,control=control,cells=n,control_cells=cn)
    summary=dict(contexts=contexts.tolist(),targets=len(targets),challenge_overlap=sorted(set(targets)&set(panel())),measured_genes=int(measured.sum()),filtered_cells=int(len(cells)),guide_ko_max_difference=max_error,guide_umi_max_difference=0,source=file_identity(root/'processed.zip'),script=file_identity(__file__),control='Olfactory cutting controls, split by control target; NOT non-targeting guides',design='Two dual-guide Cas9 constructs per target; pass_qc and no detected arm gain/truncation')
    atomic_json(out/'manifest.json',summary);print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':main()
