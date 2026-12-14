import numpy as np
import pytest
from actx import radio_mirror as h

b,m=h.b,h.m


def test_closed_footprint_and_axis_ties():
    a=np.array([0.,.2,.25*b.P,359.5,180.,359.875])
    y,j,ok=b.reflect(a)
    np.testing.assert_array_equal(ok,[True,True,False,True,True,True])
    np.testing.assert_allclose(j[ok],[0.,0.,0.,180.,0.])
    np.testing.assert_allclose(y[ok],[0.,359.8,.5,180.,.125])
    z=b.geometry(a,np.full(len(a),-36.9))
    np.testing.assert_equal(z['main'][2],ok)
    with pytest.raises(ValueError):
        b.reflect(a,2.)


@pytest.mark.parametrize('case',['main','wide','shifted','high','oddaxis'])
def test_mask_is_symmetric(case):
    rng=np.random.default_rng(4096)
    a=rng.uniform(0.,360.,500)
    d=rng.uniform(-40.,-30.,500)
    width=b.P if case in ['wide','shifted'] else b.P/2.
    y=b.reflect(a,width,b.P/2. if case=='shifted' else 0.)[0]
    v=b.geometry(np.r_[a,y],np.r_[d,d])
    v['flux']=np.full(1000,45.)
    r=b.select(v,'sumss','overlap',case)
    g,k=np.array_split(r.i,2)
    np.testing.assert_equal(k,g+500)
    assert 40<len(g)<480
    x1,x2=np.split(r.q,2)
    np.testing.assert_allclose(x1,-x2,atol=1.e-10)
    np.testing.assert_allclose(m.root(r.q)[0],0.,atol=1.e-10)


def test_known_conditional_odds():
    q=np.r_[np.full(75,.5),np.full(25,-.5)]
    z=m.root(q)[0]
    np.testing.assert_allclose(z,np.log(3.))
    assert abs(m.audit(q,z)['score'])<1.e-9
    with pytest.raises(ValueError):
        m.root(abs(q))


def test_threshold_perturbation_with_arbitrary_even_sensitivity():
    # Fixed multiplicative modulation, exact count slope, even weighting in |Q|.
    rng=np.random.default_rng(451221)
    n=360000
    q=rng.uniform(-.7,.7,n)
    g=-.19
    f=22.*(1.+q*q*.25)*np.exp(g*q+rng.exponential(1./1.3,n))
    keep=f>=40./b.STEP
    y=m.statistics(q[f>=40.],keep.sum(),(f>=40.*b.STEP).sum())
    np.testing.assert_allclose(y,[1.3*g,1.3,g],atol=.025)


def test_paired_deletions_include_unshared_regions():
    a=m.Model(np.array([.2,.3,.4]),np.array([1,3]),
        np.array([[.3,.2,.1],[.1,.4,.5]]),np.array([.4,.6]))
    c=m.Model(np.array([.1,.4,.4]),np.array([2,3]),
        np.array([[.4,.3,.3],[.2,.3,.1]]),np.array([.7,.3]))
    d=m.paired(a,c)
    np.testing.assert_allclose(d.delete,[a.delete[0]-c.value,a.value-c.delete[0],
                                          a.delete[1]-c.delete[1]])
    np.testing.assert_allclose(d.share,[.4,.7,.6])
