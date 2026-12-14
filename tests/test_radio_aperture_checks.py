import numpy as np
from actx import radio_aperture_checks as c


def test_threshold_segments_match_nominal_occupancy():
    rng=np.random.default_rng(154)
    peak=rng.integers(0,3,(50,6))
    data=dict(peak=peak,mask=(peak>0)@(1<<np.arange(6)))
    data['mask']=data['mask'][:,None]
    np.testing.assert_equal(c.masks(data,1),c.p.flags(data))


def test_offset_average_and_deletions_with_varying_support():
    rng=np.random.default_rng(278)
    b=np.repeat(np.arange(11001,11009),200)
    n=len(b)
    q=rng.random(n)>.4
    h=c.m.match(b,[],q,~q)
    y=rng.normal(size=(n,4,2))
    bits=np.where(rng.random((n,9))<.3,4,0)
    bits[:200,0]=1
    bits[200:400,1]=8
    data=dict(mask=bits)
    _,terms=c.shifted(h,y,data)
    g=c.g
    def gap(t):
        z=[]
        for i in range(9):
            f,v=g.compare(t,y,*c.p.flags(data,slot=i))
            z.append(g.targets(v).sum(axis=0)/f['all'].mass.sum())
        return z[0]-np.mean(z[1:],axis=0)
    np.testing.assert_allclose([z['delta'] for z in terms],gap(h),atol=1.e-12)
    loo=[gap(c.m.match(b,[],q&(b!=j),(~q)&(b!=j))) for j in np.unique(b)]
    np.testing.assert_allclose([z['se'] for z in terms],np.sqrt(7.)*np.std(loo,axis=0),atol=1.e-12)
