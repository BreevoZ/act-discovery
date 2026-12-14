from itertools import product

import numpy as np
import pytest
from actx import act_filter_interpolation as u


def test_continuous_shift_envelope():
    bound,leb=u.geometry_error(4000,16)
    assert bound==pytest.approx(5.160793615285279e-10,abs=1.e-22)
    assert leb>1.
    np.testing.assert_allclose(u.geometry_error(4000,2),[(4000*np.pi/21600)**2/8.,1.])
    for n in (3,0,34):
        with pytest.raises(ValueError):
            u.geometry_error(4000,n)
    assert len(u.mode_checks())==18


def exhaustive(y,h,g):
    # Enumerate the faces for a minimum and vertices for the maximum.
    # Free coordinates at a minimum must all equal mean/(1-g).
    lo,hi=y-h,y+h
    n=len(y)
    scores=[]
    for corner in product((-1,0,1),repeat=n):
        a=np.array(corner)
        free=a==0
        v=np.where(a==-1,lo,np.where(free,0.,hi))
        if free.any():
            den=n*(1.-g)-free.sum()
            if den<1.e-12:
                continue
            v[free]=v.sum()/den
        if np.all((lo<=v)&(v<=hi)):
            scores.append(u.moment(v,g))
    return min(scores),max(scores)


def test_product_of_intervals():
    rng=np.random.default_rng(12443)
    for n,g in [(2,.5),(3,.35),(4,.4),(5,.05)]:
        y=rng.normal(size=(15,n))
        y[:2]=0.
        h=rng.uniform(.01,1.5,y.shape)
        h[0]=0.
        h[2,::2]=0.
        best=u.minimizing(y,h,g)
        worst=u.maximizing(y,h,g)
        ref=np.array([exhaustive(v,d,g) for v,d in zip(y,h)])
        np.testing.assert_allclose(np.stack([u.moment(z,g) for z in (best,worst)],axis=1),
                                   ref,atol=5.e-12)
        with pytest.raises(ValueError):
            u.maximizing(y,h,.97)


@pytest.mark.parametrize('g', [.05,.5])
def test_crossings_and_rescaling(g):
    rng=np.random.default_rng(12453)
    for level in (0.,15.):
        y=rng.normal(size=(32,8))+level
        d=rng.uniform(.1,2.,y.shape)
        w=rng.uniform(.5,1.,len(y))
        w/=w.sum()
        p,q=[u.threshold(f*y,d,w,g) for f in (1.,2.)]
        assert p['angle']<=p['upper']
        assert p['lower']==pytest.approx(p['upper'],rel=1.e-9)
        assert p['attained']==pytest.approx(g)
        assert q['upper']==pytest.approx(2.*p['upper'])


def test_two_phase_exact_condition():
    # 1/2 when either component vanishes, independently of the other.
    for z in (-.3,.3):
        q=u.threshold(np.array([[1.,z]]),np.array([[1.,2.]]),np.ones(1),.5)
        np.testing.assert_allclose(q['upper'],.15,atol=1.e-10)
