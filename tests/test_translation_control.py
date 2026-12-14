import numpy as np
import pytest
from actx import translation_control as r


def test_off_only():
    rng=np.random.default_rng(904858)
    v=rng.normal(size=(5,7,7))
    for x in [v,v[0]]:
        a=r.contrasts(x[...,1:,1:])[-1]
        p=np.stack([r.pair(x,i,j) for j in range(2,7) for i in range(1,j)])
        d=np.einsum('aij,...ij->...a',r.m.D,x)
        np.testing.assert_allclose(a,p.mean(axis=0),atol=1.e-13)
        np.testing.assert_allclose(a,d[...,1:].mean(axis=-1),atol=1.e-13)
        z=x.copy()
        z[...,0,:]=1.e4
        z[...,:,0]=2.e4
        check=np.einsum('aij,...ij->...a',r.m.D,z)
        np.testing.assert_allclose(a,check[...,1:].mean(axis=-1),atol=1.e-10)
    with pytest.raises(ValueError):
        r.contrasts(np.ones((3,1)))


def test_identical_masks():
    y=r.sample(np.random.default_rng(412),6,12,1.,1,1.)
    assert y.shape==(6,12,5)
    np.testing.assert_allclose(y[:,:,3:],0.,atol=1.e-13)
