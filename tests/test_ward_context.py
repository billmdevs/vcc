"""Protect axis handling and null effects in the context-calibration experiment."""
import sys
from pathlib import Path
import numpy as np
import torch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from ward_context_model import Calibrator,features,predict


def test_context_features_follow_gene_identity_not_target_position():
    genes=np.array(['G2','G1','G3']);targets=np.array(['G1','absent']);p=np.array([.1,.6,.3]);base=np.array([[.2,-.1,0],[0,.3,-.2]])
    center=np.array([1.,2.,3.]);f=features(base,p,targets,genes,center)
    np.testing.assert_allclose(f[0,:,3],np.log1p(.6e6),rtol=1e-6)
    assert np.all(f[1,:,3]==0) and np.all(f[1,:,5]==0)
    np.testing.assert_allclose(f[0,:,4],np.log1p(p*1e6)-center,rtol=1e-6)


def test_initial_model_is_identity_and_preserves_null_target():
    genes=np.array(['A','B','C']);base=np.array([[0.,0.,0.],[.1,-.3,.2]],dtype='float32');p=np.array([.2,.3,.5]);f=features(base,p,['A','B'],genes,np.zeros(3))
    model=Calibrator().eval();q=predict(model,f,p,torch.zeros(7),torch.ones(7),'cpu',True)
    np.testing.assert_allclose(q,base,rtol=3e-7,atol=0)
    np.testing.assert_array_equal(q[0],np.zeros(3))
    assert np.isfinite(q).all()


def test_prediction_commutes_with_gene_permutation():
    rng=np.random.default_rng(8);genes=np.array(['A','B','C','D']);targets=np.array(['B','C']);p=np.array([.1,.2,.3,.4]);base=rng.normal(size=(2,4)).astype('float32');center=rng.normal(size=4).astype('float32');order=np.array([3,1,0,2]);model=Calibrator().eval()
    with torch.no_grad():model.net[-1].weight.fill_(.1)
    q=predict(model,features(base,p,targets,genes,center),p,torch.zeros(7),torch.ones(7),'cpu',True)
    qp=predict(model,features(base[:,order],p[order],targets,genes[order],center[order]),p[order],torch.zeros(7),torch.ones(7),'cpu',True)
    np.testing.assert_allclose(qp,q[:,order],rtol=2e-6,atol=1e-7)


def test_inference_uses_the_training_effect_bound():
    base=np.array([[9.,-8.,1.]],dtype='float32');p=np.ones(3)/3
    f=features(base,p,['A'],np.array(['A','B','C']),np.zeros(3))
    q=predict(Calibrator().eval(),f,p,torch.zeros(7),torch.ones(7),'cpu')
    np.testing.assert_allclose(q,[[6.,-6.,1.]])
