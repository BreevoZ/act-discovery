import numpy as np
from actx import act_filter_stack_delete as q


def test_lattice_with_proportional_amplitudes():
    rng=np.random.default_rng(12391)
    n=73
    where=q.k.w.loc(rng.uniform(0.,360.,n),rng.uniform(-40.,-25.,n))
    x=rng.normal(size=n)
    for c in [.59,1.12]:
        values,peak=q.scores(where,np.column_stack([x,x*c]),threads=1)
        np.testing.assert_allclose(values,c*c/q.k.BASE,atol=1.e-10,rtol=0.)
        assert (peak['length']==0)==(c<.95)


def test_refit_count_and_independence():
    rng=np.random.default_rng(2299)
    n=278
    ra=np.linspace(.01,359.9,n)
    x=rng.normal(size=(n,8,8))
    d=rng.normal(size=(n,8,3))
    m=np.ones(n,bool)
    test=np.tile(np.arange(8)<4,(n,1))
    v=q.f.Data(ra,~test,test,x,d,m,m)
    env=q.e.Envelope(np.eye(4),.97,np.full(5,1.e-9))
    a,g=q.refits(v,env)
    assert a.shape[0]==sum(len(t[3]) for t in g)+1
    width,phase,sl,blocks,_=g[0]
    idx=q.f.s.s.region(v.ra,width,phase)==blocks[1]
    v.x[idx]*=1.15
    b,_=q.refits(v,env)
    np.testing.assert_allclose(a[sl.start+1],b[sl.start+1],atol=1.e-11)
