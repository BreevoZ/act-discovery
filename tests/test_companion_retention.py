import numpy as np
import pytest
from actx import companion_retention as r


@pytest.mark.parametrize('weighted',[False,True])
def test_preserve_strata_drop_unsupported_and_normalize(weighted):
    rng=np.random.default_rng(4417)
    size=258
    field=rng.integers(0,5,size)
    cell=rng.integers(0,6,size)
    near=rng.random(size)<.4
    clean=rng.random(size)<.68
    w=rng.uniform(.4,2.,size) if weighted else np.ones(size)
    y=rng.normal(size=size)
    h=r.m.match(cell,[field],near,~near,w)
    rows,data,(base,kept)=r.stages(h,clean,dict(y=y),parts=True)
    compare=np.zeros((6,5))
    lost=np.zeros((6,2))
    for c in range(6):
        for j in range(5):
            u=(cell==c)&(field==j)
            a,b=u&near,u&~near
            if not np.any(a&clean) or not np.any(b&clean):
                continue
            mass=1./(1./w[a].sum()+1./w[b].sum())
            compare[c]+=mass*np.r_[1.,[np.average(y[k],weights=w[k]) for k in (a,b,a&clean,b&clean)]]
            for arm,k in enumerate([a,b]):
                lost[c,arm]-=mass*np.sum(w[k&~clean]*y[k&~clean])/w[k].sum()
    cells,m,change=data['y']
    np.testing.assert_equal(cells,np.flatnonzero(compare[:,0]))
    np.testing.assert_allclose(compare[cells],np.c_[m,base.totals(y),kept.totals(y)])
    np.testing.assert_allclose(change,compare[cells,3:]-compare[cells,1:3])
    assert len(base.row)<len(h.row)
    assert clean[kept.row].all()
    expected=(lost[:,0]-lost[:,1]).sum()/m.sum()
    got=next(k['delta'] for k in rows if k['stage']=='removed')
    assert np.isclose(got,expected)


def test_signed_sparse_positions_and_cap():
    v=dict(row=np.array([0,0,1,1,2,3]),slot=np.array([0,1,2,7,0,0]),
         dist=np.array([10.,1.,4.,7.,12.,2.]),win=np.array([1,0,1,1,1,0],bool),
         flux=np.array([142.,18.,2.,5.,9.,30.]))
    a=r.scores(dict(mask=np.zeros((4,9))),v)
    np.testing.assert_equal(a['count'],[1.,-.25,0.,0.])
    np.testing.assert_equal(a['flux'],[100.,-7./8.,0.,0.])
    np.testing.assert_equal(a['total'],[142.,-7./8.,0.,0.])


def test_no_common_strata_rejected_and_unchanged_cut_gives_zero():
    cell=np.repeat([1,2,3,4],4)
    near=np.arange(16)%2==0
    h=r.m.match(cell,[],near,~near)
    with pytest.raises(ValueError):
        r.support(h,near)
    a,b=r.support(h,np.ones(16,bool))
    np.testing.assert_equal(a.weight,b.weight)
    np.testing.assert_equal(a.row,b.row)
