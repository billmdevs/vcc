import json
import numpy as np
import pytest
import scipy.sparse as sp
from vcc26.deep.programs import ProgramLibrary


def test_program_mapping_and_no_context_leak(tmp_path):
    from vcc26.backbone.library import assert_held_out
    (tmp_path/'metadata.json').write_text(json.dumps({'corpora':['replogle_k562_gwps']}))
    np.savez(tmp_path/'model.npz',genes=np.array(['A','B','C']),mean=np.zeros(3),basis=np.array([[1.],[1.],[0.]])/np.sqrt(2))
    class Evidence:
        def predict(self,*args,**kw):return np.array([1.,1.,0.])
    model=ProgramLibrary(Evidence(),tmp_path,rank=1)
    actual=model.predict('unseen_target',np.array(['C','B','unmeasured','A']),np.full(4,100.),shrink=1.)
    np.testing.assert_allclose(actual,[0,1,0,1],atol=1e-7)
    with pytest.raises(ValueError):assert_held_out(model.corpora,'K562')


def test_gpu_sampler_determinism_mean_and_technical_zeros():
    torch=pytest.importorskip('torch')
    if not torch.cuda.is_available():pytest.skip('CUDA unavailable')
    from vcc26.engine.gpu import GPUGenerator
    rng=np.random.default_rng(12)
    controls=sp.csr_matrix(rng.poisson(np.array([20.,6.,1.,.2,0.]),size=(4000,5)))
    engine=GPUGenerator(controls,pooled=True,iterations=4)
    effect=np.array([0.,1.,0.,0.,0.])
    a=engine.generate(effect,n_cells=4000,rng=np.random.default_rng(13))
    b=engine.generate(effect,n_cells=4000,rng=np.random.default_rng(13))
    assert (a!=b).nnz==0
    desired=np.asarray(controls.sum(axis=0)).ravel()*2**effect;desired/=desired.sum()
    observed=np.asarray(a.sum(axis=0)).ravel()/a.sum()
    np.testing.assert_allclose(observed,desired,atol=.007)
    assert a[:,4].nnz==0 and a[:,3].nnz>0
    assert a.data.min()>=0 and np.max(a.sum(axis=1))<=1000000


def test_competition_bundle_explicitly_requests_identical_cell_baseline(tmp_path,monkeypatch):
    from vcc26.evalx import tierA
    real=tmp_path/'real.h5ad';real.write_bytes(b'fixture identity')
    calls=[]
    def fake_run(args):
        calls.append(args);out=tmp_path
        if '-o' in args:
            from pathlib import Path
            out=Path(args[args.index('-o')+1]);out.mkdir(parents=True,exist_ok=True)
            (out/'manifest.json').write_text('{}')
    monkeypatch.setattr(tierA,'_run',fake_run)
    result=tierA.build_bundle(real,tmp_path/'evaluation')
    baseline=next(args for args in calls if args[0]=='baseline')
    assert baseline[baseline.index('--emit')+1]=='tile'
    assert result.parent.name=='baseline_tile'
