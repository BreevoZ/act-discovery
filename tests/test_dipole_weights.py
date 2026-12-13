"""Z4 checks independent of the real sky reduction."""
from itertools import combinations
from math import comb
import io
from types import SimpleNamespace
import numpy as np
import pandas as pd
import pytest
from actx import dipole_marks as dm,dipole_weights as w,dipole_maps as maps,dipole_mass as m


def test_four_factor_allocation():
    rng=np.random.default_rng(7338)
    a=rng.lognormal(size=(100,4))
    y=rng.normal(size=100)
    def mean(s):
        return np.average(y,weights=a[:,list(s)].prod(axis=1))
    lookup={k:i for i,k in enumerate(dm.FACTORS)}
    v=[mean([]) if key=='unit' else mean([lookup[c] for c in key]) for key in dm.SUBSETS]
    design=w.allocation()
    result=pd.Series(v+[mean([])]*len(dm.CONDITIONS),index=design.index)@design
    assert result.change==pytest.approx(np.average(y,weights=a.prod(axis=1))-y.mean())
    for i,k in enumerate(dm.FACTORS):
        # Equivalent subset formula, without enumerating permutations.
        phi=sum((mean(s+(i,))-mean(s))/(4*comb(3,n))
               for n in range(4) for s in combinations([j for j in range(4) if j!=i],n))
        assert result['add_'+k]==pytest.approx(phi)


def test_partition_balance_and_singletons():
    d=pd.DataFrame(dict(ntile=[1,1,1,1,1,1,2,3],north=[1,1,1,1,0,0,0,0],
        z=[1.01,1.07,1.01,1.10,1.07,1.07,1.07,1.07],fraction=[.7,.7,.8,.7,.7,.7,.7,.7],
        C=[2,4,1,3,5,1,3,4]))
    v,n,active=dm.multiplier(d,'exact')
    assert n==6 and active==4
    np.testing.assert_allclose(v,[2/3,4/3,1,1,5/3,1/3,1,1])
    uniform=d.assign(C=1.)
    for key in dm.CONDITIONS:
        q,_,count=dm.multiplier(uniform,key)
        assert count==0 and np.all(q==1.)


def test_real_weight_reduction():
    rng=np.random.default_rng(985)
    size=5*401
    a=pd.DataFrame(dict(block=15000+np.arange(size)//401,tracer=1,north=True,
          fraction=.75,ntile=1,kind=1,deep=False,z=1.23,C=rng.integers(1,6,size=size),I=rng.lognormal(size=size),
          Z=rng.lognormal(size=size),R=.5))
    a['weight']=a.C*a.I*a.Z*a.R
    val=rng.normal(size=size)
    rows=[]
    for b,s in a.groupby('block'):
        rows.extend(dm.reduce(s,np.ones((len(s),1)),dict(k=val[s.index]),parts=['all']))
    c=w.allocation()
    blocks,n,y,S,delete=w.scores(pd.DataFrame(rows),['k'],c)
    assert n==size
    i=list(c.columns).index('change')
    def direct(mask):
        return np.average(val[mask],weights=a.weight.values[mask])-np.mean(val[mask])
    assert y[i,0]==pytest.approx(direct(a.index>=0))
    np.testing.assert_allclose(delete[i,:,0],[direct(a.block!=b) for b in blocks])
    np.testing.assert_allclose(S.sum(axis=1),0.,atol=2.e-15)


def test_archive_and_mask():
    member=SimpleNamespace(isfile=lambda:True,size=3)
    arc=SimpleNamespace(extractfile=lambda m:io.BytesIO(b'abc'))
    with pytest.raises(ValueError):
        maps.read_verified(arc,member,dict(bytes=3,sha256='wrong'))
    with pytest.raises(ValueError):
        maps.read_verified(arc,member,dict(bytes=6,sha256='wrong'))
    mask=np.ones((3,11),bool)
    mask[1,6]=False
    mask[2,0]=False
    out=m.submask(mask,'symmetric')
    assert not out[1,5] and not out[1,6] and out[1,7] and not out[2,0]
    assert mask[1,5]
    ix=np.nonzero(out)
    a=np.arange(len(ix[0]))
    z=m.scattered(a,ix,mask.shape)
    np.testing.assert_array_equal(z[ix],a)
    assert not z[~out].any()
