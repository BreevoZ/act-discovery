from itertools import permutations
from math import comb
import numpy as np
import pytest
from actx import microwave_interaction as g


def test_inverse_probability_formula():
    for n in [1,3,8,17]:
        k=np.arange(n+1)
        for p in [0.,.01,.35,.9,1.]:
            mass=np.array([comb(n,j) for j in k])*(1.-p)**k*p**(n-k)
            val=(1.-p)*np.dot(mass,g.weights(True,k,n))
            assert val==pytest.approx(1.-p**(n+1))
    with pytest.raises(ValueError):
        g.weights(True,9,8)


def test_distinct_fields_direct():
    rng=np.random.default_rng(94229)
    n=11
    sky=np.repeat([0,1,2],n)
    z=rng.normal(size=(len(sky),3))
    blank=g.weights(rng.integers(2,size=len(sky)),rng.integers(3,9,size=len(sky)),8)
    lab=np.tile([0]*5+[1]*5+[-1],3)
    code,den,a,b=g.totals(sky,[(lab,z)],blank,'correct')
    for j,c in enumerate(code):
        terms=np.zeros(7)
        for ia,ja in permutations(np.flatnonzero((sky==c)&(lab==0)),2):
            for ib,jb in permutations(np.flatnonzero((sky==c)&(lab==1)),2):
                w=blank[ia]*(1.-blank[ja])*blank[ib]*(1.-blank[jb])
                terms+=w*np.r_[1.,z[ia]-z[ib],z[ja]-z[jb]]
        goal=terms*2.5/(20.*20.)
        np.testing.assert_allclose(np.r_[den[j,0],a[j,0],b[j,0]],goal,atol=1.e-13)


def test_recover_constant_interaction():
    sky=np.repeat(np.arange(6),12)
    lab=np.tile([0]*5+[1]*7,6)
    blank=np.tile([0.,1.]*6,6)
    z=sky+5.*(lab==0)+2.*blank+3.*(lab==0)*blank
    for mode in ['correct','raw']:
        _,w,u,v=g.totals(sky,[(lab,z[:,None])],blank,mode)
        row=g.results(w,u,v)[0]
        assert row['value']==pytest.approx(3.)
        assert row['miss']==pytest.approx(8.)
        assert row['hit']==pytest.approx(5.)
        assert row['se']<1.e-12
    assert not g.design(np.array([[1.],[.1],[-.2]]))['valid']
