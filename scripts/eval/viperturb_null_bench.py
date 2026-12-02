"""Fixed-weight, context-held-out test of independent K562 measurements.

K562 study mixtures keep the total K562 context weight fixed. This is a
pseudobulk development test; it does not assert an official overall improvement.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import json,time
import numpy as np
from vcc26.atlas import Screen,realize,profile
from vcc26.challenge import axis,panel
from vcc26.evalx.local_suite import suite
ROOT=DATA_ROOT/'campaign/20260930/viperturb_null_bench';ROOT.mkdir(parents=True,exist_ok=True)
end=time.monotonic()+900
while not (DATA_ROOT/'atlas/viperturb_k562/complete.json').exists():
    if time.monotonic()>end:raise TimeoutError('Atlas not complete')
    time.sleep(5)
allgenes=axis();pan=set(panel());screens={s:Screen.load(s) for s in ['orion_hct116','orion_hek293t','replogle_k562_gwps','viperturb_k562','vcc2025_h1']};results=[]
for held,other in [('orion_hek293t','orion_hct116'),('orion_hct116','orion_hek293t'),('vcc2025_h1','orion_hct116')]:
 h=screens[held];k=screens['replogle_k562_gwps'];v=screens['viperturb_k562'];o=screens[other]
 gs=np.flatnonzero(h.measured&k.measured&v.measured&o.measured);genes=allgenes[gs]
 eligible=pan if held!='vcc2025_h1' else set(h.row)-{'non-targeting'}
 targets=sorted(t for t in eligible if all(t in s.row for s in [h,k,v,o]) and min(h.targets.iloc[h.row[t]][['cells_a','cells_b']])>=25)
 ctrl=h.control_halves(gs);p=ctrl.sum(0);p/=p.sum();hs=h.halves(targets,gs);ta=profile(hs[0])-profile(ctrl[0]);tb=profile(hs[1])-profile(ctrl[1]);gi={g:i for i,g in enumerate(genes)}
 own=np.array([gi.get(t,-1) for t in targets]);rows=np.flatnonzero(own>=0)
 ta[rows,own[rows]]=0;tb[rows,own[rows]]=0
 lk=k.log_ratio(targets,gs,5);lv=v.log_ratio(targets,gs,5);lo=o.log_ratio(targets,gs,5)
 # Estimate a study background using unexpressed source targets only, excluding
 # both the challenge panel and this evaluation panel. No held responses enter.
 vp=v.control_proportions(np.arange(len(allgenes)))*1e6;lookup={g:i for i,g in enumerate(allgenes)}
 nulls=[t for t in v.row if t in lookup and t not in pan and t not in targets and vp[lookup[t]]<.1 and v.cells[t]>=20]
 ns=v.halves(nulls,gs).sum(axis=(0,1));vc=v.control_halves(gs).sum(0)
 bg=np.log2(np.maximum(ns/ns.sum(),1e-12)/np.maximum(vc/vc.sum(),1e-12))
 bg[vc==0]=0;print('null background',held,len(nulls),int(v.cells.reindex(nulls).sum()),flush=True)
 centered=lv-bg
 counts_k=k.cells.reindex(targets).to_numpy();counts_v=v.cells.reindex(targets).to_numpy();cw=np.minimum(.5,counts_v/np.maximum(counts_v+counts_k,1))[:,None]
 arms={'baseline':.5*lo+.5*lk,'vip_quarter':.5*lo+.5*(.75*lk+.25*lv),'vip_half':.5*lo+.5*(.5*lk+.5*lv),'vip_count_weight':.5*lo+.5*((1-cw)*lk+cw*lv),'vip_replace':.5*lo+.5*lv,'vip_centered_quarter':.5*lo+.5*(.75*lk+.25*centered),'vip_centered_half':.5*lo+.5*(.5*lk+.5*centered)}
 for tag,lfc in {k:v for k,v in arms.items() if k in ['baseline','vip_centered_quarter','vip_centered_half']}.items():
  pred=realize(p,np.clip(.9*lfc,-3,3));pred[rows,own[rows]]=0
  raw,sc=suite(pred,ta,tb,genes=genes,targets=targets)
  result=dict(held=held,tag=tag,n_targets=len(targets),genes=len(genes),**raw,between=sc['between']);results.append(result);print(json.dumps(result),flush=True)
  np.savez_compressed(ROOT/f'{held}_{tag}.npz',targets=np.array(targets),genes=np.asarray(genes,dtype=str),lfc=np.clip(.9*lfc,-3,3),pred=pred,truth_a=ta,truth_b=tb)
 (ROOT/'results.json').write_text(json.dumps(results,indent=2))
