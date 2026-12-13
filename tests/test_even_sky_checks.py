import numpy as np
from actx import even_sky_checks as c


def test_quadratic_signs_and_angular_wrap():
    rng=np.random.default_rng(917)
    positions=np.array([[359.,0.],[2.,0.],[20.,0.],[31.,0.]])
    sets=list(c.edges(positions))
    assert list(zip(*sets[0][2:]))==[(0,1)]
    assert set(zip(*sets[1][2:]))=={(1,2),(2,3)}
    n=18
    z=rng.normal(size=(n,5))
    d=rng.uniform(size=z.shape)
    z[:,1]=z[:,0]
    d[0,0]=z[0,0]=0.
    a=c.standardized(z,d)
    np.testing.assert_allclose((a*a).sum(axis=0),(d>0.).sum(axis=0))
    signs=2.*rng.integers(0,2,(6,n))-1.
    block=15000+np.arange(n)
    for tag,lo,hi,i,j,x in c.summaries(block,z,d):
        got=c.statistics(signs,i,j,x)
        for k,w in enumerate(signs):
            transformed=list(c.summaries(block,z*w[:,None],d))
            match=[v for name,u,h,_,_,v in transformed if (tag,lo,hi)==(name,u,h)]
            assert len(match)==1
            np.testing.assert_allclose(got[k],match[0].sum(axis=0),atol=1.e-10)
