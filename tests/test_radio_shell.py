import numpy as np
import pytest
from actx import radio_shell_data as s


def test_native_constant_and_beam_angular_phases():
    x=np.array([180.,180.002,359.9999,17.,17.])
    y=np.array([-60.,-4.,-14.,-.25, .25])
    i,_,_,w,k,q=s.layout(x,y)
    mean=s.weights(len(x),i,k,w)
    np.testing.assert_allclose(mean(w*0.+4.3),4.3,atol=2.e-12,rtol=0.)
    keep=np.array([True,False,True,True,True])
    ratios=s.gaussian(i,k,w,q,keep)
    r=2.*np.arcsin(np.sqrt(q))/s.im.ARCMIN
    for j,f in enumerate(s.WIDTHS):
        g=np.exp(-4.*np.log(2.)*(r/f)**2)
        cap=s.cap(mean(g))
        np.testing.assert_allclose(cap[keep,0],cap[keep,1]*ratios[:,j],atol=1.e-12)
        np.testing.assert_allclose(cap[-1],cap[-2],atol=1.e-12)
        for m,(a,b) in enumerate(s.RANGES):
            good=(r<=b)&((r>a)|(a==0.))
            expected=np.array([np.average(g[good&(i==t)],weights=w[good&(i==t)]) for t in range(len(x))])
            np.testing.assert_allclose(mean(g)[:,m],expected,atol=1.e-12)
    assert not s.gaussian(i,k,w,q,~np.ones(len(x),bool)).size
    with pytest.raises(ValueError):
        s.layout(x,y-22.)


def test_aggregate_ratios_apply_within_component():
    rng=np.random.default_rng(88983)
    n=160
    data=dict(ra=np.zeros(n),dec=np.full(n,-20.),flux=rng.choice([3.,5.,80.,500.],n),
              neighbor=rng.uniform(1.,9.,n),cluster=rng.uniform(3.,50.,n))
    val=rng.normal(size=(n,2,4,len(s.RANGES)))
    ratio=rng.uniform(.5,2.,(n,len(s.WIDTHS)))
    out=s.reduce(data,np.arange(n),val,ratio)
    z=s.cap(val[:,0]-val[:,1])
    beam=z[...,0,None]-ratio[:,None,:]*z[...,1,None]
    z0=(data['neighbor']>3.)&(data['cluster']>10.)&(data['flux']<500.)
    for k,(band,ok) in enumerate(zip(out['band'],out['stable'])):
        use=(z0==ok)&(data['flux']>=s.b.BANDS[band])&(data['flux']<s.b.BANDS[band+1])
        np.testing.assert_equal(out['n'][k],use.sum())
        np.testing.assert_allclose(out['residual'][k],beam[use].sum(axis=0))
        np.testing.assert_allclose(out['values'][k],val[use].sum(axis=0))


def test_missing_annulus_fails():
    with pytest.raises(ArithmeticError):
        s.weights(1,np.array([0]),np.array([0]),np.array([1.]))


def test_layout_matches_all_six_direct_intervals():
    rng=np.random.default_rng(8183)
    ra=rng.uniform(0,360,200)
    dec=rng.uniform(-62.,22.,200)
    i,x,y,w,edge,q=s.layout(ra,dec)
    use=4.*q<=4.*np.sin(.5*s.d.EDGE[-1]*s.im.ARCMIN)**2
    j,col,row,_,area=s.b.h.layout(ra,dec)
    for old,new in zip([j,col,row,area],[i,x,y,w],strict=True):
        np.testing.assert_equal(old,new[use])

def test_independent_contrasts_and_aligned_block_sums():
    from actx import radio_shell as h
    rng=np.random.default_rng(7458)
    n=180
    v=rng.normal(size=(n,2,4,len(s.RANGES)))
    x=dict(n=rng.integers(1,30,n),cell=rng.integers(0,17,n),values=v,
           beam=rng.normal(size=(n,5)),residual=rng.normal(size=(n,4,5)))
    use=np.arange(n)%3>0
    k,m,t,b,r=h.aggregate(x,use)
    z=h.pieces(t)
    np.testing.assert_allclose(z[...,0]-z[...,1],z[...,4])
    np.testing.assert_allclose(z[...,3:5],s.cap(t))
    np.testing.assert_allclose(z[:,0]-z[:,1],z[:,2])
    np.testing.assert_allclose(m.sum(),x['n'][use].sum())
    for j,c in enumerate(k):
        i=use&(x['cell']==c)
        np.testing.assert_allclose(t[j,2],(v[i,0]-v[i,1]).sum(axis=0),atol=1.e-13)
        np.testing.assert_allclose(r[j],x['residual'][i].sum(axis=0))
