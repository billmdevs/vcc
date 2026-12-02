"""Build a challenge-axis atlas from verified VIPerturb raw RNA counts.

Repeated NTC barcodes across the three author-provided bins are deduplicated.
The random-half atlas is a development summary, not an independent study split.
Per-cell guide and sample metadata remain preserved in the imported Parquet files.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse,json,time,sys
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pseudobulk_atlas import Accumulator,compact,column_map
from vcc26.challenge import axis
from vcc26.provenance import complete,file_identity

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,default=DATA_ROOT/'campaign/20260930/viperturb_import');a=ap.parse_args()
    roots=[a.root/s for s in ['binA_v2','binB','binC_v2']];out=DATA_ROOT/'atlas/viperturb_k562';out.mkdir(parents=True,exist_ok=True)
    if (out/'complete.json').exists():raise FileExistsError('VIPerturb atlas is already complete')
    deadline=time.monotonic()+900
    while not all((r/'complete.json').exists() for r in roots):
        if time.monotonic()>deadline:raise TimeoutError('Imports did not complete')
        time.sleep(5)
    torch.set_num_threads(8);genes=axis();meta=[pd.read_parquet(r/'root_meta_data.parquet') for r in roots]
    labelset=set().union(*[set(m.gene.astype(str)) for m in meta]);labelset.discard('NO-TARGET');labelset.add('non-targeting')
    expected=int((meta[0].gene=='NO-TARGET').sum());acc=Accumulator(len(genes),'viperturb_k562',sorted(labelset),expected)
    seen=set();control_totals={};duplicates=0;measured=None;processed=0;start_time=time.time()
    direct={};manifest=pd.read_csv(DATA_ROOT/'raw/viperturb2026/genome_wide_manifest.txt',sep=r'\s+')
    for root,m in zip(roots,meta):
        matrices=json.loads((root/'matrices.json').read_text());spec=[s for s in matrices if s['path']=='root.assays/RNA.layers/counts']
        if len(spec)!=1:raise ValueError('Expected exactly one raw RNA counts matrix')
        spec=spec[0];ax=np.load(spec['axes']);cells=ax['cells'];source_genes=ax['genes']
        if not np.array_equal(m.index,cells):raise ValueError('Metadata does not align with RNA columns')
        if len(set(source_genes))!=len(source_genes):raise ValueError('Duplicated gene symbols require explicit aggregation')
        cmap=column_map(source_genes,genes);mask=np.isin(genes,source_genes)
        if measured is not None and not np.array_equal(mask,measured):raise ValueError('Bin gene axes differ')
        measured=mask;i,p,x=[np.load(spec['arrays'][k],mmap_mode='r') for k in ['i','p','x']]
        if len(p)!=len(cells)+1 or p[0]!=0 or p[-1]!=len(x) or len(x)!=len(i):raise ValueError('Invalid sparse pointers')
        labels=m.gene.astype(str).to_numpy();labels[labels=='NO-TARGET']='non-targeting'
        for start in range(0,len(cells),4000):
            stop=min(start+4000,len(cells));p0,p1=int(p[start]),int(p[stop]);data=x[p0:p1]
            if not np.isfinite(data).all() or (data<0).any() or (data!=np.floor(data)).any():raise ValueError('Counts must be finite nonnegative integers')
            full=sp.csr_matrix((data,i[p0:p1],p[start:stop+1]-p0),shape=(stop-start,len(source_genes)))
            totals=np.asarray(full.sum(1)).ravel()
            if not np.array_equal(totals,m.nCount_RNA.iloc[start:stop].to_numpy()):raise ValueError('Raw counts disagree with nCount_RNA metadata')
            keep=np.ones(stop-start,bool)
            for off,barcode in enumerate(cells[start:stop]):
                if barcode in seen:
                    if labels[start+off]!='non-targeting':raise ValueError('Duplicate perturbed barcode across bins')
                    if control_totals[barcode]!=totals[off]:raise ValueError('Repeated control metadata changed')
                    keep[off]=False;duplicates+=1
                else:
                    seen.add(barcode)
                    if labels[start+off]=='non-targeting':control_totals[barcode]=totals[off]
            if not keep.any():continue
            block=full[keep];lab=labels[start:stop][keep]
            ptr,idx,counts=compact(block.indptr,cmap[block.indices],block.data)
            aligned=sp.csr_matrix((counts,idx,ptr),shape=(len(lab),len(genes)))
            # Independently accumulate a few targets on CPU to verify GPU aggregation.
            if not direct:
                direct={t:np.zeros(len(genes),dtype=np.float64) for t in sorted(set(lab)-{'non-targeting'})[:4]}
            for t in set(lab)&set(direct):direct[t]+=np.asarray(aligned[lab==t].sum(0)).ravel()
            acc.add(ptr,idx,counts,lab);processed+=len(lab)
            if start%40000==0:print(root.name,start,'unique cells',processed,'seconds',round(time.time()-start_time),flush=True)
        del full,block,i,p,x
    for t,total in direct.items():
        got=acc.sums[:,acc.index[t]].sum(0).cpu().numpy();np.testing.assert_array_equal(got,total)
    table=pd.DataFrame(dict(target=acc.targets,cells_a=acc.cells[0],cells_b=acc.cells[1],umi_a=acc.umis[0],umi_b=acc.umis[1]))
    census=table.set_index('target');observed=(census.cells_a+census.cells_b).reindex(manifest.gene.replace({'NO-TARGET':'non-targeting'}))
    if not np.array_equal(observed.to_numpy(),manifest.cell_count.to_numpy()):raise ValueError('Deduplicated target census disagrees with authors manifest')
    if len(control_totals)!=expected or duplicates!=2*expected:raise ValueError('Unexpected control duplication pattern')
    np.save(out/'sums.npy',acc.sums.float().cpu().numpy());np.save(out/'measured.npy',measured);table.to_csv(out/'targets.csv',index=False)
    sp.save_npz(out/'controls.npz',acc.reservoir_matrix())
    identity=dict(imports=[file_identity(r/'complete.json') for r in roots],code=file_identity(__file__),study='VIPerturb-seq',context='K562',half_split='random cells; not independent guides/studies')
    report=dict(unique_cells=processed,duplicate_controls_dropped=duplicates,control_cells=expected,targets=len(acc.targets)-1,measured_genes=int(measured.sum()),seconds=time.time()-start_time,checks=['all RNA cell totals vs metadata','all target counts vs author manifest','four direct CPU target sums vs GPU','NTC deduplication'])
    complete(out/'complete.json',identity,[out/n for n in ['sums.npy','measured.npy','targets.csv','controls.npz']],**report)
    print('COMPLETE',json.dumps(report),flush=True)
