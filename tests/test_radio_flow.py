import numpy as np
from actx import radio_flow as r


def test_boundary_edges():
    a=np.array([True,False,False,True,True,False])
    x=np.array([.99,1.,2.,2.01,3.,1.-1.e-8])
    y=np.array([1.5,1.,2.3,.1,0.,.3])
    b=r.flow(a,x,y)
    np.testing.assert_allclose(b[:,:4].sum(axis=1),1.)
    np.testing.assert_allclose(b[:,4]-b[:,5],9.*(b[:,1]-b[:,2]))
    np.testing.assert_allclose(b[:,1],[0.,.75,.5,0.,0.,.5])
    np.testing.assert_allclose(b[:,3],[0.,.25,.5,0.,0.,.5])


def test_parity_separation():
    c=np.exp(1j*2.*np.pi*(np.arange(3)+.5)/3.)
    anchor=np.tile(np.repeat(c,2)[:,None],(1,2))
    # Larger symmetric errors for high classes, same conditional mean.
    d=np.array([.8,-.8,0.,0.,.8,-.8])[:,None]
    t=r.terms(anchor,anchor*np.exp(1j*d)).sum(axis=0)
    z=r.decomposition(t[None,None])[0,2]
    assert z[3]>.09 and abs(z[4])<1.e-12
    # Small signed offsets at a common absolute displacement.
    shift=np.array([.2,.2,.2,-.2,-.2,-.2])[:,None]
    v=r.terms(anchor,anchor*np.exp(1j*shift)).sum(axis=0)
    z=r.decomposition(v[None,None])[0,2]
    assert z[4]>.09 and abs(z[3])<1.e-12
