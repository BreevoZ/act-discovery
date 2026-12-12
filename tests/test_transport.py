import numpy as np
import pandas as pd
from actx.transport import family,tails,assemble,simultaneous
from actx.transport_checks import selection_bound,direct


def test_actual_rectangles_and_edge_inclusion():
    g=np.arange(8)%3
    n=np.array([7,7,6,12,8,20,25,6])
    r=np.array([9.,10.,11.,15.,13.,24.99,25.,17.])
    q=np.arange(16.).reshape(8,2)
    cuts=family()
    a,b,i,o=tails(g,n,r,q,cuts,3)
    for k,row in enumerate(cuts.itertuples()):
        x=(n>=row.n_in)&(r>=row.L_in)
        y=(n>=row.n)&(r>=row.L)
        assert a[k]==x.sum() and b[k]==y.sum()
        np.testing.assert_equal(np.bincount(g[x],weights=q[x,0],minlength=3),i[:,k])
        np.testing.assert_equal(np.bincount(g[y],weights=q[y,1],minlength=3),o[:,k])


def test_joint_transport_bound_pointwise():
    gen=np.random.default_rng(47105)
    n=gen.integers(4,23,480)
    l=gen.uniform(5,40,len(n))
    w=gen.random(len(n))
    for m,d in [(1,3),(1,5),(2,10)]:
        cin=n+gen.integers(0,m+1,len(n))
        lin=l+gen.uniform(0,d,len(n))
        cuts=family()
        f=selection_bound(w,cin,n,lin,l,(cin>=6)&(lin>=10),(n>=6)&(l>=10),cuts)
        ok=((cuts.model=='gain')&(cuts.m>=m)&(cuts.amount>=d))|(cuts.model=='loss')
        assert (f[ok]<=1.e-12).all()


def test_score_and_maximum():
    gen=np.random.default_rng(470891)
    n=300
    a=pd.DataFrame(dict(ra=np.arange(n),dec=1.,Ngal=gen.integers(6,17,n),
                        selected=True,richness=gen.uniform(10.,34.,n)))
    q={'primary':gen.normal(size=(n,2))}
    cuts=family().iloc[:26]
    direct(a,q,cuts)
    tab,s=assemble(a,q,cuts,minimum=12)
    np.testing.assert_allclose((s*s).sum(0),1.)
    j=simultaneous(tab,s,draws=1999)
    assert 1.5<j.critical[0]<3.5
    for _,g in j.groupby(['n_in','L_in','sign']):
        np.testing.assert_allclose(g.simultaneous_p,g.simultaneous_p.values[0])
