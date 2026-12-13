import numpy as np
import pytest
from actx import radius_depth as a


@pytest.mark.parametrize('seed',[3,6,9,11])
def test_hidden_weights(seed):
    rng=np.random.default_rng(seed)
    n=8000
    x=rng.uniform(size=(n,len(a.FEATURES)))
    x[:,0]=np.where(x[:,0]<.5,.5,.65)
    x[:,1]=x[:,1]>.5
    x[:,3]=x[:,3]>.7
    x[:,4]=3+np.floor(x[:,4]*3)
    x[:,7:9]=np.floor(4*x[:,7:9])
    x[:,18:]=(x[:,a.V]-.5)**2
    real=rng.random(n)<(.22+.21*x[:,13]-.12*x[:,2])
    for name in a.MODELS:
        w,info=a.calibrate(real,x,name,113)
        assert w.sum()>200.
        np.testing.assert_allclose(w@real,w@(~real),rtol=1.e-10)
        mask=a.JOINT if name=='joint' else a.V
        if name!='environment':
            np.testing.assert_allclose((w*(2.*real-1.))@x[:,mask]/w.sum(),0.,atol=1.e-7)
        if name!='radial':
            code=a.b.strata(x)
            np.testing.assert_allclose(np.bincount(code,weights=w*(2.*real-1.)),0.,atol=1.e-8)
