"""Frozen count-based KOLF transfer screen followed by official confirmation.

The count atlas must be complete. Six predeclared mixtures are screened on four
existing development contexts. Only a surviving configuration reaches emitted
cell scoring on H1/Jurkat/HepG2. These contexts are repeatedly used development
data; no result is described as a private leaderboard guarantee.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json
from pathlib import Path
import numpy as np
from vcc26.atlas import Screen,realize
from vcc26.challenge import axis
from vcc26.evalx.local_suite import suite
from vcc26.provenance import file_identity


def source_effects(screen,targets,genes):
    if isinstance(screen,np.lib.npyio.NpzFile):
        rows={str(t):i for i,t in enumerate(screen['targets'])};cols={str(g):i for i,g in enumerate(screen['genes'])}
        have=np.array([t in rows for t in targets]);valid=np.array([g in cols for g in genes]);effect=np.zeros((len(targets),len(genes)))
        values=screen['lfc'];rr=np.array([rows[t] for t in np.asarray(targets)[have]],dtype=int);cc=np.array([cols[g] for g in np.asarray(genes)[valid]],dtype=int)
        effect[np.ix_(np.flatnonzero(have),np.flatnonzero(valid))]=values[np.ix_(rr,cc)]
        return np.clip(effect,-3,3),have[:,None]&valid[None,:]
    allgenes=axis();index={g:i for i,g in enumerate(allgenes)}
    valid=np.array([g in index and screen.measured[index[g]] for g in genes]);cols=np.array([index[g] for g in genes[valid]])
    have=np.array([t in screen.row and screen.cells[t]>=50 for t in targets]);effect=np.zeros((len(targets),len(genes)))
    if have.any():
        # Normalize source proportions on its complete challenge gene axis.
        values=screen.log_ratio(list(np.asarray(targets)[have]),np.arange(len(allgenes)),prior_cells=5)
        effect[np.ix_(np.flatnonzero(have),np.flatnonzero(valid))]=values[:,cols]
    return np.clip(effect,-3,3),have[:,None]&valid[None,:]


def blend(base,effects,mask,weight,normmatch):
    candidate=np.where(mask,(1-weight)*base+weight*effects,base)
    if normmatch:candidate*=np.linalg.norm(base,axis=1,keepdims=True)/np.maximum(np.linalg.norm(candidate,axis=1,keepdims=True),1e-10)
    return np.clip(candidate,-3,3)


def main(args):
    args.out.mkdir(parents=True,exist_ok=True);data=DATA_ROOT;screen=np.load(args.source_effects) if args.source_effects else Screen.load('kolf2026')
    prefix='denoised' if args.source_effects else 'count'
    settings=[dict(tag=f'{prefix}_w{w:g}_norm{int(norm)}',weight=w,normmatch=norm) for w in [.1,.25,.5] for norm in [False,True]]
    records=[];scores={a['tag']:[] for a in settings};baseline={}
    metadata=dict(source=file_identity(args.source_effects if args.source_effects else data/'atlas/kolf2026/complete.json'),script=file_identity(__file__),profile_math=file_identity(realize.__code__.co_filename),settings=settings,prior_cells=5,
                  gate='Per development context: PDS drop <=.003, NMAE-proxy increase <=.005; mean PDS gain >=.003. Then highest mean PDS gain. No board forecast.')
    (args.out/'metadata.json').write_text(json.dumps(metadata,indent=2))
    for path in sorted(args.inputs.glob('*_inputs.npz')):
        d=np.load(path);genes=d['genes'];targets=d['targets'];base=d['baseline'];effects,mask=source_effects(screen,targets,genes)
        own={g:i for i,g in enumerate(genes)}
        for arm in [dict(tag='baseline',weight=0,normmatch=False)]+settings:
            lfc=blend(base,effects,mask,arm['weight'],arm['normmatch']);pred=realize(d['control_p'],lfc)
            for i,t in enumerate(targets):
                if t in own:pred[i,own[t]]=0
            raw,sc=suite(pred,d['truth_a'],d['truth_b'],genes=genes,targets=targets)
            rec=dict(context=path.stem,**arm,targets=len(targets),genes=len(genes),**raw,between=sc['between']);records.append(rec)
            print('FAST',json.dumps(rec),flush=True)
            if arm['tag']=='baseline':baseline[path.stem]=rec
            else:scores[arm['tag']].append(rec)
    eligible=[]
    for setting in settings:
        rows=scores[setting['tag']];delta=float(np.mean([r['pds']-baseline[r['context']]['pds'] for r in rows]))
        passed=all(r['pds']>=baseline[r['context']]['pds']-.003 and r['nmae']<=baseline[r['context']]['nmae']+.005 for r in rows) and delta>=.003
        if passed:eligible.append((delta,setting))
    best=max(eligible,key=lambda pair:pair[0])[1] if eligible else None
    (args.out/'results.json').write_text(json.dumps(dict(fast=records,selected=best),indent=2));print('SELECTED',best,flush=True)
    if best is None or args.fast_only:return
    # Effects are generated solely from public sources and the locked incumbent
    # effect artifacts. Fast development labels above select a mixture; treated
    # official fixture cells never enter the prediction itself. Context reuse
    # makes this confirmation developmental, not a new untouched test.
    from emission_probe import run,parse_arm
    locations={'H1':(data/'campaign/20260909/fixtures/H1-8b792aeda4504351',data/'campaign/20260909/evaluation/H1-8b792aeda4504351-ab4712ba919c'),
      'jurkat':(data/'campaign/20260911/fixtures/jurkat_100',data/'campaign/20260911/confirmation/evaluation/jurkat_100'),
      'hepg2':(data/'campaign/20260911/fixtures/hepg2_100',data/'campaign/20261001/hepg2_scorer')}
    official=[]
    for held in args.contexts:
        fixture,scorer=locations[held]
        previous=(data/'campaign/20261001/confirm_kolf_zscore'/held) if held!='hepg2' else data/'campaign/20261001/confirm_kolf_norm_hepg2'/held
        d=np.load(previous/'baseline.npz');effect,mask=source_effects(screen,d['targets'],d['genes']);candidate=blend(d['lfc'],effect,mask,best['weight'],best['normmatch'])
        work=args.out/held;work.mkdir(exist_ok=True);path=work/'candidate.npz';np.savez_compressed(path,targets=d['targets'],genes=d['genes'],lfc=candidate)
        for seed in args.seeds:
            for tag,root,file in [('baseline',previous,previous/'baseline.npz'),('count_kolf',work,path)]:
                spec=f'{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,pool:visible,seed:{seed}'
                result=run(parse_arm(spec),fixture,root,file,scorer);official.append(dict(context=held,**result))
                (args.out/'official.json').write_text(json.dumps(official,indent=2))
    print('COMPLETE official confirmation; inspect per-context regressions before any submission',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--source-effects',type=Path);p.add_argument('--fast-only',action='store_true');p.add_argument('--contexts',nargs='+',choices=['H1','jurkat','hepg2'],default=['H1','jurkat','hepg2']);p.add_argument('--seeds',nargs='+',type=int,default=[0,1]);main(p.parse_args())
