import numpy as np
import pytest
from actx import act_filter_envelope as e


def test_positive_hull_and_piece_selection():
    x=np.linspace(0.,1.,83)
    mat=e.bern(x)
    assert mat.min()==0.
    np.testing.assert_allclose(mat.sum(axis=1),1.)
    np.testing.assert_allclose(mat@np.linspace(0.,1.,e.NODES),x,atol=1.e-15)
    with pytest.raises(ValueError):
        e.bern([1.01])
    for k in e.SEGMENTS:
        stats=e.bound(k)
        assert 0.<stats['quad']<stats['exact']<e.ROUND
        v=e.approximate(e.coeff(k),x)
        w=e.b.representation([((.8+.3*t)*k,0.) for t in x])
        np.testing.assert_allclose(v,w[:,::2],atol=1.e-11,rtol=0.)


def test_site_guard_works_for_mixtures():
    r,w,_=e.pixels(np.array([80.,.03,180.1]),np.array([-35.,-42.4,-54.]))
    obs=e.b.moments(w,r)
    sites=e.Sites(None,obs,abs(w).sum(axis=-1))
    for k in e.SEGMENTS:
        env=e.constraints(sites,k)
        c=np.array([.92,-.751,.87,-1.18])
        c=c*(e.CAP/abs(env.matrix@c).max())
        worst=env.guard(c,e.CAP)
        assert e.CAP<worst<e.TARGET
        for cut,roll in [(k,0.),(k,.2),(.8*k,0.),(k*1.1,.17)]:
            z=(w@e.b.radial(r,cut,roll,n=115))[:,:,0]
            assert np.all(z[:,0]>0.)
            assert np.max(abs(z[:,1:]@c)/z[:,0])<=worst+1.e-12
        with pytest.raises(ValueError):
            e.Envelope(env.matrix,0.,env.error).guard(c,e.CAP)


def test_frame_matrix_and_linear_values_agree():
    rng=np.random.default_rng(121102)
    x=rng.normal(size=(11,5,8))
    d=rng.uniform(-.3,-.15,size=(11,5))
    y=e.contrasts(x,d)
    np.testing.assert_allclose(y[:,:,0]+y[:,:,1],x[:,:,0]+d*x[:,:,1])
    with pytest.raises(ValueError):
        e.contrasts(x,d[:,0])
