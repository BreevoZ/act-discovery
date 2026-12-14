import numpy as np
import pytest
from astropy.coordinates import angular_separation
from actx import radio_uniform_sums as a


def test_coordinates_seeds_zones_and_equal_solid_angle():
    for j,name in enumerate(a.b.AREAS):
        l,u=a.b.BOUNDS[j]
        lo,hi=np.sin(np.deg2rad([l,u]))
        for h in [0,1]:
            x,y=a.b.points(name,h,power=11)
            np.testing.assert_array_equal(a.b.points(name,h,power=11),(x,y))
            assert np.all((y>=l)&(y<u)&(x>=0.)&(x<360.))
            s=(np.sin(np.deg2rad(y))-lo)/(hi-lo)
            hist=np.histogram2d(x/360.,s,bins=(64,32),range=((0.,1.),(0.,1.)))[0]
            np.testing.assert_equal(hist,np.ones((64,32)))
    np.testing.assert_equal(a.b.zone('south',np.array([-50.1,-50.,-49.9,-39.5,-36.])),[0,0,1,2,2])
    with pytest.raises(ValueError):
        a.b.points('north',3,power=5)


def test_layout_exactly_matches_old_domain():
    rng=np.random.default_rng(794103)
    ra=rng.uniform(0.,360.,1200)
    dec=rng.uniform(-34.5,22.6,1200)
    v=a.h.layout(ra,dec)
    for old,new in zip(a.d.layout(ra,dec),v,strict=True):
        np.testing.assert_array_equal(new,old)


def test_southern_layout_by_spherical_enumeration():
    x=np.array([180.,.00001,359.998,21.,178.05,222.,180.0036])
    y=np.array([-62.7,-61.,-39.98,-58.,-60.,-38.,-62.8])
    i,u,v,k,area=a.h.layout(x,y)
    assert np.max(abs((21600.-120.*x[i]-u+21600.)%43200.-21600.))>10.
    for j in range(len(x)):
        row,col=np.mgrid[-20:21,-24:25]
        rows=row+int(np.rint(7559.5+120.*y[j]))
        cols=(col+int(np.rint(21600.-120.*x[j])))%43200
        ra,dec=180.-cols/120.,(rows-7559.5)/120.
        d=60.*np.rad2deg(angular_separation(*map(np.deg2rad,[x[j],y[j],ra,dec])))
        inside=d<=a.d.EDGE[-1]
        np.testing.assert_equal(u[i==j],cols[inside])
        np.testing.assert_equal(v[i==j],rows[inside])
        np.testing.assert_equal(k[i==j],np.searchsorted(a.d.EDGE,d[inside]))
        np.testing.assert_allclose(area[i==j],np.cos(np.deg2rad(dec[inside])))


def test_occupancy_and_counts():
    rng=np.random.default_rng(762)
    n=307
    num=rng.poisson(.23,(n,6))
    flux=rng.uniform(3.,100.,(n,6))*(num>0)
    for j,r in enumerate(a.d.RADII):
        u,v,h=a.h.regions(num,j).T
        p,q,b=a.h.regions(flux,j,True).T
        idx=a.d.EDGE<=r
        other=(a.d.EDGE>r)&(a.d.EDGE<=np.sqrt(2.)*r)
        np.testing.assert_equal(u,num[:,idx].sum(axis=1))
        np.testing.assert_equal(v,num[:,other].sum(axis=1))
        np.testing.assert_equal(h,u+v)
        np.testing.assert_equal(p,flux[:,idx].max(axis=1))
        np.testing.assert_equal(q,flux[:,other].max(axis=1))
        np.testing.assert_equal(b,np.maximum(p,q))


def test_moments_and_paired_veto_by_direct_sums():
    import math
    rng=np.random.default_rng(14310)
    n=180
    group=rng.integers(0,7,n)
    keys,x=a.design(group)
    count=rng.poisson(.54,(n,3))
    val=rng.normal(size=(n,4,2))
    stats=a.moments(x,val,count)
    raw=np.column_stack([np.ones(n),val[...,0]-val[...,1]])
    status=count>0
    second=rng.random((n,3))<.2
    both=a.paired(x,raw,status,second)
    for j,key in enumerate(keys):
        idx=np.flatnonzero(group==key)
        for m in range(3):
            w=count[idx,m]
            mult=np.array([[1,k,math.comb(k,2),math.comb(k,3),math.comb(k,4),
                          k==0,k==1,k==2,.75**k,.5**k,.25**k] for k in w])
            np.testing.assert_allclose(stats[j,m],mult.T@raw[idx],atol=1.e-12)
            for code in range(4):
                ok=(w>0)==bool(code&1)
                ok&=second[idx,m]==bool(code&2)
                np.testing.assert_allclose(both[j,m,code],raw[idx[ok]].sum(axis=0))
