import numpy as np
import scipy.sparse as sp
from vcc26.context_response import covariance
from vcc26.atlas import TS


def test_covariance_recovers_biological_variation_after_counting_noise():
    rng=np.random.default_rng(37)
    p=np.full(8,1/8)
    direction=np.array([.02,-.02,.01,-.01,0,0,0,0])
    state=rng.choice([-1,1],size=5000)
    x=np.array([rng.multinomial(2000,p+s*direction) for s in state])
    got=covariance(sp.csr_matrix(x),p,np.eye(8))
    true_direction=TS/(1+TS*p)*direction
    expected=np.outer(true_direction,true_direction)
    assert np.linalg.norm(got-expected)/np.linalg.norm(expected)<.12
    assert np.linalg.eigvalsh(got).min()>-1e-9
