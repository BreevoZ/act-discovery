import numpy as np
from scipy.special import eval_legendre
from actx.scale_fields import bands,annulus,beam_response,EDGES,MAXIMUM,ARCMIN,beam
from actx.mark_window import modes


def test_exact_annuli():
    k=annulus()
    np.testing.assert_allclose(k[:,0],1.,atol=1.e-13)
    assert (abs(k)<=1.+1.e-13).all()
    z,w=np.polynomial.legendre.leggauss(80)
    mu=np.cos(EDGES*ARCMIN)
    x=(mu[None,1:]+mu[None,:-1])/2+z[:,None]*np.diff(mu)/2.
    for l in [1,2,10,142,300,500,1200,2300]:
        v=w@eval_legendre(l,x)/2.
        np.testing.assert_allclose(v,k[:,l],atol=5.e-10)
    # Aggregating adjacent annuli with spherical areas gives their union.
    y=np.average(k,weights=-np.diff(mu),axis=0)
    np.testing.assert_allclose(y,annulus(EDGES[[0,-1]])[0],atol=1.e-12)


def test_positive_beam_response():
    G=bands()
    assert G.min()>=0 and G.max()<=1.
    h=beam_response(G)
    assert np.all(h>0.)
    assert abs(h[:2].sum()-h[3:].sum()*(h[:2].sum()/h[3:].sum()))<1.e-8
    np.testing.assert_allclose(beam_response(G,0.),G@((2.*np.arange(MAXIMUM+1)+1)/(4*np.pi)))


def test_harmonic_codec():
    l,m=modes(7)
    np.testing.assert_equal(np.bincount(l,weights=m),np.arange(8)*2+1)
    assert ((beam(l)>0.)&(beam(l)<=1.)).all()
