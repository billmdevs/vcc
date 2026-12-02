"""Official cell test of the compact KOLF augmentation, frozen scale=3, mix=.25.
Reuses development contexts; this is not independent hidden-panel proof.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json
from pathlib import Path
import anndata as ad
import numpy as np
import scipy.sparse as sp
from emission_probe import run,parse_arm
from kolf_zscore_bench import load_zscores,log_std
from vcc26.challenge import axis
from vcc26.hybrid import HybridPredictor
from vcc26.provenance import file_identity

def main(args):
    args.out.mkdir(parents=True,exist_ok=True);data=DATA_ROOT
    locations={'H1':(data/'campaign/20260909/fixtures/H1-8b792aeda4504351',data/'campaign/20260909/evaluation/H1-8b792aeda4504351-ab4712ba919c'),
               'jurkat':(data/'campaign/20260911/fixtures/jurkat_100',data/'campaign/20260911/confirmation/evaluation/jurkat_100')}
    locations['hepg2']=(data/'campaign/20260911/fixtures/hepg2_100',data/'campaign/20261001/hepg2_scorer')
    locations['HEK293T']=(data/'campaign/20261001/fixtures/hek_panel100',data/'campaign/20261001/hek_panel_scorer')
    if args.fixture is not None:
        if ',' in args.contexts:raise ValueError('Fixture override requires one context')
        locations[args.contexts]=(args.fixture,args.scorer or args.fixture.parent/'scorer')
    cfg_path=data/'submissions/20260929_cap_grade/effects/config.json'
    cfg=json.loads(cfg_path.read_text())['identity']['config'];records=[]
    metadata=dict(variant=args.variant,contexts=args.contexts,seeds=args.seeds,production=file_identity(cfg_path),script=file_identity(__file__),compact_source=file_identity(data/'corpora/kolf2026/download_manifest.json'),selection='Development confirmation; visible controls only; fixed scale 3 and mix .25',fixtures={name:str(pair[0]) for name,pair in locations.items() if name in args.contexts.split(',')})
    (args.out/'experiment.json').write_text(json.dumps(metadata,indent=2))
    for held in args.contexts.split(','):
        fixture,scorer=locations[held];meta=json.loads((fixture/'manifest.json').read_text());ts=np.array(meta['targets'])
        a=ad.read_h5ad(fixture/'visible.h5ad');genes=a.var_names.to_numpy().astype(str);counts=sp.csr_matrix(a.X)
        if not (a.obs.target_gene.astype(str)=='non-targeting').all():raise ValueError('Visible data contains treated cells')
        cp=np.asarray(counts.sum(0)).ravel().astype(float);cp/=cp.sum();full=axis();idx={g:i for i,g in enumerate(full)}
        valid=np.array([g in idx for g in genes]);ix=np.array([idx.get(g,0) for g in genes]);p=np.zeros(len(full));p[ix[valid]]=cp[valid];p/=p.sum()
        base=np.zeros((len(ts),len(genes)));base[:,valid]=HybridPredictor(cfg,held_out=held).predict(ts,p)[:,ix[valid]]
        z,have,measured=load_zscores(ts,genes);converted=z*log_std(counts)[None,:]/np.log(2)
        mask=have[:,None]&measured[None,:]&(cp[None,:]*1e6>=.5)
        candidate=np.clip(np.where(mask,.75*base+.75*converted,base),-3,3)
        if args.variant=='normmatch':
            candidate*=np.linalg.norm(base,axis=1,keepdims=True)/np.maximum(np.linalg.norm(candidate,axis=1,keepdims=True),1e-10)
            candidate=np.clip(candidate,-3,3)
        root=args.out/held;root.mkdir(exist_ok=True)
        for tag,effects in [('baseline',base),('kolf',candidate)]:
            path=root/f'{tag}.npz'
            if path.exists():
                with np.load(path) as old:
                    np.testing.assert_array_equal(old['lfc'],effects)
                    np.testing.assert_array_equal(old['targets'],ts)
                    np.testing.assert_array_equal(old['genes'],genes)
            else:np.savez_compressed(path,targets=ts,genes=genes,lfc=effects)
        for seed in map(int,args.seeds.split(',')):
            for tag in ['baseline','kolf']:
                spec=f'{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,pool:visible,seed:{seed}'
                use_root=root
                if tag=='baseline':
                    previous=data/'campaign/20261001/confirm_kolf_zscore'/held
                    if (previous/'baseline.npz').exists():
                        with np.load(previous/'baseline.npz') as old:np.testing.assert_array_equal(old['lfc'],base)
                        use_root=previous
                result=run(parse_arm(spec),fixture,use_root,use_root/f'{tag}.npz',scorer)
                records.append(dict(context=held,**result));(args.out/'results.json').write_text(json.dumps(records,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--contexts',default='H1,jurkat');p.add_argument('--seeds',default='0');p.add_argument('--variant',choices=['blend','normmatch'],default='blend');p.add_argument('--fixture',type=Path);p.add_argument('--scorer',type=Path);main(p.parse_args())
