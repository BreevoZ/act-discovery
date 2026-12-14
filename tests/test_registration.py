import numpy as np
import pandas as pd
import pytest
from actx import registration as r


def test_native_and_shifted_over_wrap():
    t=pd.DataFrame(dict(ra=[.001,210.],dec=[-57.,-21.]))
    u,v=r.p.positions(t.ra.values,t.dec.values)
    ra,dec=r.locations(t,'both')
    w,n=r.p.positions(ra,dec)
    delta=60.*r.g.vector(u,v,w,n)
    assert np.all(delta.imag>14.9) and np.all(delta.real>8.)
    s=dict(center=np.repeat([0,1],9),slot=np.tile(np.arange(9),2),
        west=delta.real.ravel(),north=delta.imag.ravel())
    for model,target in [('native',delta),('both',delta*0.)]:
        z=r.project(t,s,model)
        np.testing.assert_allclose(z['west']+1j*z['north'],target.ravel(),atol=1.e-8)
    with pytest.raises(ValueError):
        r.project(t,s,(2.,2.))


def test_weighted_gaussian():
    z=dict(center=np.array([0,0,0,1,1],int),slot=np.array([1,0,0,0,1]),
        west=np.array([14.,0.,10.,0.,65.]),north=np.zeros(5),weight=np.array([1.,2.,4.,2.,1.]))
    a,b=r.score(z,2,survey=True)
    np.testing.assert_allclose(a[2],np.exp(-.5)/8.)
    np.testing.assert_allclose(a[1],2.+4.*np.exp(-.5*(10./14.)**2))
    np.testing.assert_allclose(b,[2.,2.,0.])
    np.testing.assert_allclose(r.score(z,2,unique=True)[0,0],-np.exp(-.5)/8.)
