from fractions import Fraction as F
import numpy as np
import pytest
from actx import slice_response as m


@pytest.mark.parametrize('n,s',[(3,.5),(3,1.25),(6,2.),(6,3.01),(10,5.),(27,21.75),(63,14.25)])
def test_tail_integrals(n,s):
    threshold=np.r_[m.DECILES,.025,.975]
    ref=np.array([m.rational(n,F(s),F(float(q))) for q in threshold])
    z=m.tail(n,s,threshold)
    np.testing.assert_allclose(z,ref,atol=2.e-10)
    r=m.bins(n,s)
    np.testing.assert_allclose(r,m.bins(n,n-s)[::-1],atol=2.e-10)
    coarse=m.bins(n,s,np.arange(6)/5.)
    np.testing.assert_allclose(coarse,r[::2]+r[1::2],atol=1.e-12)


@pytest.mark.parametrize('n,s',[(3,1.67),(4,.49),(13,6.98),(40,15.5)])
def test_geometric_moment_constraints(n,s):
    # Integral over q of N(x>=q) is s. Integral of 2q N(x>=q) is sum x_i^2.
    mu,var=m.ss.moments(n,s)
    q,w=np.polynomial.legendre.leggauss(n+4)
    pieces=np.unique([0.,s%1.,1.])
    first=second=0.
    for lo,hi in zip(pieces[:-1],pieces[1:]):
        v=lo+(q+1.)*.5*(hi-lo)
        z=m.tail(n,s,v)
        first=first+.5*(hi-lo)*(w@z)
        second=second+(hi-lo)*((w*v)@z)
    np.testing.assert_allclose(first,[s,0.],atol=2.e-10)
    np.testing.assert_allclose(second,[mu+s*s/n,np.sqrt(var)],atol=2.e-10)


def test_invalid_and_extreme():
    for n,s,q in [(2,1.,[0.,1.]),(3,0.,[.1]),(4,1.,[np.nan]),(4,1.,[-1.])]:
        with pytest.raises(ValueError):
            m.tail(n,s,q)
    with pytest.raises(ValueError):
        m.bins(6,3.,[0.,.2,.2,1.])
    t=m.bins(np.array([3,100,512]),np.array([1.e-8,5.,250.]))
    assert np.isfinite(t).all()
    np.testing.assert_allclose(t[0,0],[3.,0.])
