"""Controlled comparisons for learned programs and GPU count generation.

Uses existing exact scorer and disjoint-control fixtures. Each result records
source/model identities, inputs, seed, full configuration and raw scorer files.
"""
import argparse,gc,json,time
from pathlib import Path
import anndata as ad
import numpy as np
import scipy.sparse as sp
from vcc26.provenance import atomic_json,cache_valid,complete,digest,file_identity,source_identity,stable_seed
from vcc26.backbone.library import TransferLibrary,assert_held_out
from vcc26.deep.programs import ProgramLibrary
from vcc26.deep.crossscreen import CrossScreenLibrary
from vcc26.deep.centered import CenteredLibrary
from vcc26.engine.calibrated import CalibratedGenerator
from vcc26.engine.gpu import GPUGenerator
from vcc26.engine.generate import assemble_prediction
from vcc26.evalx.campaign import bridge_controls,de_diagnostics
from vcc26.evalx.tierA import build_bundle,run_pred,scale_scores


def run(fixture,configs,work):
    fixture=Path(fixture);work=Path(work)
    meta=json.loads((fixture/'manifest.json').read_text());context=meta['context'];targets=meta['targets']
    code=source_identity([Path(__file__),*Path('src/vcc26').rglob('*.py')])
    snapshot=work/'source_snapshots'/digest(code)
    for filename,expected in code.items():
        import hashlib
        content=Path(filename).read_bytes()
        if hashlib.sha256(content).hexdigest()!=expected:raise RuntimeError('Source changed during snapshot')
        relative=Path(filename).resolve().relative_to(Path.cwd().resolve())
        archived=snapshot/relative;archived.parent.mkdir(parents=True,exist_ok=True);archived.write_bytes(content)
    atomic_json(snapshot/'sources.json',code)
    scorer=work/'evaluation'/fixture.name;scorer.mkdir(parents=True,exist_ok=True)
    # Reuse only content-validated existing fixture anchors, preserving their provenance.
    existing=Path.home()/'vcc-data/campaign/20260909/evaluation'
    match=next((p for p in existing.glob(fixture.name+'-*') if (p/'bundle/vcc26_complete.json').exists()),None)
    if match is not None:scorer=match
    cache=scorer/'real_cache';bundle=build_bundle(fixture/'evaluation.h5ad',scorer,bundle_id=fixture.name,cache_real=cache)
    visible=ad.read_h5ad(fixture/'visible.h5ad');genes=visible.var_names.to_numpy().astype(str)
    controls=sp.csr_matrix(visible.X,dtype=np.int32);totals=np.asarray(controls.sum(axis=1)).ravel()
    cpm=np.asarray(controls.multiply(1e6/totals[:,None]).mean(axis=0)).ravel()
    records=[];libraries={};engines={}
    for config in configs:
        assert_held_out(config['corpora'],context)
        identity={'config':config,'fixture':file_identity(fixture/'complete.json'),'code':code,
                  'sources':[file_identity(Path.home()/f'vcc-data/signatures/{c}.de.parquet') for c in config['corpora']]}
        if config.get('model'):
            modelmeta=json.loads((Path(config['model'])/'metadata.json').read_text());assert_held_out(modelmeta['corpora'],context)
            identity['model']=file_identity(Path(config['model'])/'complete.json')
        root=work/'learned'/context/(config['tag']+'-'+digest(identity)[:16]);root.mkdir(parents=True,exist_ok=True)
        if cache_valid(root/'complete.json',identity):records.append(json.loads((root/'result.json').read_text()));continue
        atomic_json(root/'identity.json',identity);start=time.time();pred=root/'prediction.h5ad'
        pred_id={'parent':identity,'stage':'prediction'}
        if not cache_valid(root/'prediction.complete.json',pred_id):
            key=tuple(config['corpora'])
            if key not in libraries:libraries[key]=TransferLibrary(key,targets,Path.home()/'vcc-data/signatures',held_out=context)
            library=libraries[key]
            if config.get('model'):
                if config.get('model_type')=='centered':library=CenteredLibrary(library,config['model'],strength=config.get('strength',1.))
                elif config.get('model_type')=='crossscreen':library=CrossScreenLibrary(library,config['model'],residual=config.get('residual',.5))
                else:library=ProgramLibrary(library,config['model'],rank=config.get('rank',32),residual=config.get('residual',0.),center=config.get('center',1.))
            ek=config.get('engine','gpu')
            if ek not in engines:engines[ek]=CalibratedGenerator(controls) if ek=='cpu' else GPUGenerator(controls,pooled=ek=='gpu_pooled')
            engine=engines[ek];blocks={};lfcs=[]
            for i,t in enumerate(targets):
                lfc=library.predict(t,genes,cpm,shrink=config.get('shrink',.9),require_significance=False,max_genes=0)
                if config.get('zero'):lfc[:]=0
                if config.get('demean'):
                    raise NotImplementedError('Demeaning requires a training-derived intercept')
                blocks[t]=engine.generate(lfc,rng=np.random.default_rng(stable_seed(config.get('seed',0),context,t)))
                lfcs.append(lfc)
                if (i+1)%25==0:print(f'[{context}/{config["tag"]}] generated {i+1}/{len(targets)}',flush=True)
            a=assemble_prediction(blocks,genes,context=context);a.obs_names=['pred_'+str(i) for i in range(len(a))];a.write_h5ad(pred)
            np.savez_compressed(root/'effects.npz',targets=np.array(targets),genes=genes,lfc=np.asarray(lfcs))
            complete(root/'prediction.complete.json',pred_id,[pred,root/'effects.npz']);del blocks,a;gc.collect()
        bridge_controls(pred,fixture/'evaluation.h5ad',root/'scoring_prediction.h5ad')
        score=run_pred(root/'scoring_prediction.h5ad',fixture/'evaluation.h5ad',root/'score',cache_real=cache,write_degenes=True)
        scores=scale_scores(score,bundle,root/'scaled.csv');diag=de_diagnostics(score)
        record={'context':context,'tag':config['tag'],'config':config,**scores,**diag,'seconds':time.time()-start,'directory':str(root),'n_targets':len(targets)}
        atomic_json(root/'result.json',record);complete(root/'complete.json',identity,[root/'result.json',root/'scaled.csv',pred]);records.append(record)
        atomic_json(work/f'learned_results_{context}.json',records)
        print('RESULT '+json.dumps(record),flush=True);gc.collect()
    return records

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--fixture',required=True);p.add_argument('--configs',required=True);p.add_argument('--work',default=str(Path.home()/'vcc-data/campaign/20260910'))
    a=p.parse_args();run(a.fixture,json.loads(Path(a.configs).read_text()),a.work)
