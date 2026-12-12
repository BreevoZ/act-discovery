import numpy as np
import pandas as pd
from actx.trace_distance import overlap,circle,subdivision
from actx.trace_local import products,compensated
from actx.trace_analysis import CUTS,EDGES
from actx.balance import build
from actx.lrg_catalog import area


def test_circle_intersections():
    d=np.array([0,0.,5.,9.,25.,50.,56.,70.])
    np.testing.assert_allclose(circle(d,30,8),circle(d,8,30))
    a=np.ones(len(d))*.6
    b,c=overlap(d,a,a)
    np.testing.assert_allclose(b,c)
    np.testing.assert_allclose(b[[0,-1]],[1.,0.])
    b,c=overlap(d,a,a+.34)
    np.testing.assert_allclose(c,0.)
    assert np.all((b>=-1.e-12)&(b<1.0000001))
    import scipy.integrate
    # A separate check of the overlap area along chords parallel to the centerline.
    y=25.
    def f(x):
        return 2*min(np.sqrt(max(0.,30.**2-x*x)),np.sqrt(max(0.,8.**2-(x-y)**2)))
    s=scipy.integrate.quad(f,y-8.,30.,points=[(30.**2-8.**2+y*y)/(2*y)])[0]
    np.testing.assert_allclose(circle([y],30,8)[0],s,rtol=1.e-10)


def test_local_cancellation_and_fit():
    n=1200
    rng=np.random.default_rng(1478)
    a=pd.DataFrame(dict(ra=rng.integers(0,30,n)*10.,dec=0.,Ngal=8,source=1,
                        logM=rng.normal(-.1,.13,n),bcg=rng.normal(11.4,.17,n),z=.71+rng.normal(0,.001,n)))
    p=np.ones((n,2,len(EDGES),len(CUTS)+1,2))
    p*=np.diff(np.r_[0.,area(EDGES)])[None,None,:,None,None]
    p[:,0]*=rng.uniform(.5,4.,size=n)[:,None,None,None]
    M,N=products(p,.25)
    np.testing.assert_allclose(M.values,0.,atol=5.e-14)
    d=build(a,'logM')
    q,s,*_=compensated(d,a,M,N)
    np.testing.assert_allclose(q,0.,atol=5.e-14)
    np.testing.assert_allclose(s,0.,atol=5.e-14)
    assert np.unique(subdivision(a,3)).size>1

