"""Screen the author's compact KOLF standardized effects as a new source.

The int8 values encode mean NTC z scores, NOT LFCs. Multiplying by the visible
control log-expression SD is an explicitly approximate conversion. This script
reports development proxies only; it cannot establish a leaderboard gain.
"""
from vcc26.paths import DATA_ROOT
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from vcc26.atlas import ATLAS, Screen, profile, realize
from vcc26.challenge import axis, panel
from vcc26.evalx.local_suite import suite
from vcc26.hybrid import HybridPredictor


ROOT = DATA_ROOT/'corpora/kolf2026'


def load_zscores(targets, genes):
    meta=json.loads((ROOT/'meta.json').read_text())
    rows={t:i for i,t in enumerate(meta['perts'])};cols={g:i for i,g in enumerate(meta['genes'])}
    matrix=np.zeros((len(targets),len(genes)),dtype='float32')
    present=np.array([g in cols for g in genes]);indices=np.array([cols[g] for g in genes[present]])
    have=np.array([t in rows for t in targets]);chunks={}
    for i,t in enumerate(targets):
        if t not in rows:continue
        chunk,row=divmod(rows[t],meta['chunk_size'])
        if chunk not in chunks:
            chunks[chunk]=np.memmap(ROOT/f'chunk_{chunk}.bin',dtype='int8',mode='r').reshape(-1,meta['n_genes'])
        matrix[i,present]=chunks[chunk][row,indices].astype('float32')*meta['scale']
    return matrix,have,present


def log_std(control):
    x=control.astype('float64').tocsr(copy=True)
    x=sp.diags(1e4/np.maximum(np.asarray(x.sum(1)).ravel(),1))@x
    x.data=np.log1p(x.data)
    return np.sqrt(np.maximum(np.asarray(x.power(2).mean(0)).ravel()-np.asarray(x.mean(0)).ravel()**2,0))


def main(args):
    args.out.mkdir(parents=True,exist_ok=True)
    cfg=json.loads((DATA_ROOT/'submissions/20260929_cap_grade/effects/config.json').read_text())['identity']['config']
    allgenes=axis();reports=[]
    for held in args.contexts.split(','):
        h=Screen.load(held);gs=np.flatnonzero(h.measured);genes=allgenes[gs]
        ts=[t for t in h.row if t!='non-targeting' and min(h.targets.iloc[h.row[t]][['cells_a','cells_b']])>=50]
        if held.startswith('orion'):ts=[t for t in ts if t in set(panel())]
        if len(ts)>200:ts=sorted(ts,key=lambda t:hashlib.sha256(('kolf-probe:'+t).encode()).hexdigest())[:200]
        ts=sorted(ts)
        control=sp.load_npz(ATLAS/held/'controls.npz')[:,gs]
        cp=np.asarray(control.sum(0)).ravel().astype(float);cp/=cp.sum()
        pfull=np.zeros(len(allgenes));pfull[gs]=cp
        base=HybridPredictor(cfg,held_out={'vcc2025_h1':'H1','nadig_jurkat':'jurkat','replogle_rpe1':'RPE1','orion_hek293t':'HEK293T'}[held]).predict(ts,pfull)[:,gs]
        z,have,measured=load_zscores(ts,genes);std=log_std(control)
        converted=z*std[None,:]/np.log(2)
        good=have[:,None]&measured[None,:]&(cp[None,:]*1e6>=.5)
        hs=h.halves(ts,gs);ch=h.control_halves(gs);ta=profile(hs[0])-profile(ch[0]);tb=profile(hs[1])-profile(ch[1])
        own={g:i for i,g in enumerate(genes)}
        for i,t in enumerate(ts):
            if t in own:ta[i,own[t]]=tb[i,own[t]]=0
        arms={'baseline':base}
        for scale in [.3,1.,3.]:
            for mix in [.25,.5,1.]:
                arms[f'z{scale:g}_mix{mix:g}']=np.where(good,(1-mix)*base+mix*scale*converted,base)
        for tag,lfc in arms.items():
            lfc=np.clip(lfc,-3,3);pred=realize(cp,lfc)
            for i,t in enumerate(ts):
                if t in own:pred[i,own[t]]=0
            raw,sc=suite(pred,ta,tb,genes=genes,targets=ts)
            rec=dict(held=held,tag=tag,n_targets=len(ts),covered=int(have.sum()),genes=len(genes),**raw,between=sc['between'])
            reports.append(rec);print(json.dumps(rec),flush=True)
        np.savez_compressed(args.out/f'{held}_inputs.npz',targets=np.array(ts),genes=genes.astype(str),baseline=base,kolf_converted=converted,have=have,measured=measured,control_p=cp,truth_a=ta,truth_b=tb)
        (args.out/'results.json').write_text(json.dumps(reports,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True)
    p.add_argument('--contexts',default='vcc2025_h1,nadig_jurkat,replogle_rpe1,orion_hek293t')
    main(p.parse_args())
