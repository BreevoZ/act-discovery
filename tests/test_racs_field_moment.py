import numpy as np
import pandas as pd
import pytest
from actx import racs_field_moment as m,racs_field_moment_sim as sim


def rows():
    n=72
    l=np.arange(n)
    x=pd.DataFrame(dict(F=np.where(l%6<3,30.,70.),lr=np.sin(l)*.12,ra=(l//12)*40.,
                    p_field=l//12,tile=l//12,y=(l%3==0).astype(int),code=(l//6)%2))
    return m.b.build(x)


def test_fast_cosines():
    z=rows()
    x=z.w.lr.values
    a,b=m.cosine(z,x[None,:],11.4)
    for p,r in zip([z.ec,z.cc],[a,b]):
        d=11.4*m.b.difference(p,x)
        np.testing.assert_allclose(r[0],m.b.per_cell(p,np.cos(d)),atol=1.e-14)


def test_distinct_sources_and_weighting():
    z=rows()
    p=m.pairs(z,'main')
    assert len(p.left)==6*6 and len(np.unique(p.field))==6
    assert len(m.pairs(z,'same_band').left)==2*6
    assert len(m.pairs(z,'different_code').left)==4*6
    for i,j in zip(p.left,p.right):
        assert z.field[i]==z.field[j] and z.tile[i]==z.tile[j]
        assert len(np.intersect1d(np.concatenate(z.members[i]),np.concatenate(z.members[j])))==0
    q=m.pairs(z,'equal')
    np.testing.assert_allclose(np.bincount(p.field[p.left],weights=q.weights),np.ones(6))


def test_distinct_second_moments():
    z=rows()
    p=m.pairs(z,'main')
    c=np.full((1,len(z.mass)),.7)
    v=np.ones(len(z.mass),bool)
    r=np.where(p.field%2,.3,.8)
    h=m.measures(p,(c*r,c,c*r*r,c),v)
    assert abs(h['deficit'][0])<1.e-12
    assert h['excess'][0]==pytest.approx(.25**2)
    a=m.measures(p,(c*r.mean(),c,c*(r*r).mean(),c),v)
    assert abs(a['excess'][0])<1.e-12
    assert a['deficit'][0]==pytest.approx(.25**2)
    v[0]=False
    with pytest.raises(ValueError):
        m.measures(p,(c,c,c,c),v)


def test_continuous_variance_law():
    params=(.58,.034)
    a,b=[sim.kernel('gamma',params,t) for t in [8.,16.]]
    np.testing.assert_allclose(sim.gamma_shape(a,b),params,atol=1.e-11)
    rng=np.random.default_rng(921)
    v=rng.gamma(*params,size=100000)
    assert np.exp(-.5*16.**2*v).mean()==pytest.approx(b,abs=.004)
    with pytest.raises(ValueError):
        sim.gamma_shape(.9,.2)
