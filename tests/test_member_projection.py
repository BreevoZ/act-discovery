import numpy as np
import pytest
from actx import member_projection as p
from test_pair_adjoint import field
from test_member_shells import header

op=p.op
a=p.a


@pytest.mark.parametrize('window',a.s.MAIN)
def test_auxiliary(monkeypatch,window):
    monkeypatch.setattr(a.p.c,'MIN',1)
    monkeypatch.setattr(op,'CHUNK',21)
    sky=[field(i) for i in range(3)]
    z=a.stack([x[0] for x in sky])
    ref=a.design(z,op.CASES,window=window)
    counts=op.expected(ref,z)
    for j,(_,inputs) in enumerate(sky):
        w,rec=op.render(*inputs,ref,j)
        np.testing.assert_array_equal(rec['count'],counts[j])
        np.testing.assert_allclose(rec['direct'],op.forward(ref,j),atol=1.e-10)
        refw,n,v=a.render(*inputs,ref,j)
        np.testing.assert_allclose(w[::3],refw,atol=1.e-11)
        assert not np.any(w[-3:,inputs[0].flag!=1])


def test_gram():
    rng=np.random.default_rng(105)
    shape=(26,37)
    flag=rng.integers(0,3,size=shape)
    valid=rng.random(shape)<.6
    plane=rng.normal(size=shape+(3,))
    fields=rng.normal(size=shape+(5,))
    template=rng.normal(size=shape+(13,))
    area=rng.uniform(.7,1.,size=shape)
    w=rng.normal(size=(9,)+shape)*(flag>0)
    data=p.blank(13,9)
    fields[flag==0]=np.nan
    for part in [slice(0,7),slice(7,None)]:
        p.add(data,template[part],w[:,part],plane[part],fields[part],area[part],flag[part],valid[part])
    all_cols=np.concatenate([plane,template,fields],axis=-1)
    for j,t in enumerate([flag>0,flag==1]):
        ok=t&valid
        x=all_cols[ok]
        np.testing.assert_allclose(data['moment'][j],(x.T*area[ok])@x,atol=1.e-10)
        assert ok.sum()==data['pixels'][j]
    np.testing.assert_allclose(data['proj'],np.einsum('dyx,yxp->dp',w,template),atol=1.e-10)
    np.testing.assert_allclose(data['mapped'],w[:,flag>0]@fields[flag>0],atol=1.e-10)


def test_region_border():
    h=header()
    full=np.ones((60,81),bool)
    patch=p.cell.Patch(None,None,0.,full,None,(2375,21570))
    blocks=[14000,14059,15000,15059]
    values=np.stack([p.region(h,patch,k) for k in blocks])
    np.testing.assert_array_equal(values.sum(axis=0),1)
    assert values.sum(axis=(1,2)).min()>0
