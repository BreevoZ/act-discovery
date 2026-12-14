import numpy as np
from actx import racs_epochs_radio as r


def test_local_excludes_self_and_support_gap_across_wrap():
    ra=np.array([359.99,0.,.02,.049,5.9])
    xyz=r.o.rb.xyz(ra,np.zeros(len(ra)))
    i=np.arange(5)
    v=np.c_[i,i*2.]
    z,n,d=r.local(xyz,i,i,v,number=2,minimum=2,radius=.1)
    np.testing.assert_allclose(z[:4,0],[1.5,1.,2.,1.5])
    np.testing.assert_allclose(z[:4,1],2.*z[:4,0])
    np.testing.assert_equal(n,[2,2,2,2,0])
    assert np.isnan(z[4]).all()
    np.testing.assert_allclose(d[:4],[.03,.02,.029,.049],atol=1.e-9)


def test_outside_reference_pool_has_up_to_fixed_k():
    ra=np.array([.01,.03,.04,.052])
    xyz=r.o.rb.xyz(ra,ra*0.)
    z,n,d=r.local(xyz,np.array([1]),np.array([0,2,3]),ra[:,None],number=2,minimum=2)
    np.testing.assert_allclose(z[0,0],.025)
    assert n[0]==2
