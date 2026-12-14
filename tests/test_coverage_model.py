import numpy as np
import pytest
from actx import coverage_model as v


def test_allocation():
    a=v.DESIGN_WEIGHT
    for kind in ('first','last','share'):
        for bit in v.g.BITS:
            assert abs(a[kind+'_'+bit].sum())<1.e-15
    np.testing.assert_allclose(sum(a['share_'+bit] for bit in v.g.BITS),a['change'],atol=1.e-15)
    response=np.zeros(len(v.DESIGNS))
    response[:8]=[bool(k&3==3) for k in range(8)]
    np.testing.assert_allclose([a['share_'+bit]@response for bit in v.g.BITS],[.5,.5,0.],atol=1.e-15)
    for name in v.g.STANDARD:
        np.testing.assert_allclose(a['mix_'+name]+a['local_'+name],a['change'])


def example():
    rng=np.random.default_rng(125)
    base=(9,len(v.DESIGNS),3)
    f=len(v.e.FIELDS)
    return dict(norm=rng.uniform(.5,3.,base),sky=rng.normal(size=base+(f,3)),
       optical=rng.normal(size=base+(2,3)),counts=rng.normal(size=base+(2,3)),
       product=rng.normal(size=base+(2,f)))


def test_derivatives_and_decomposition():
    data=example()
    out={}
    for mode in v.PARTS:
        parts=v.parts(data,mode)
        b,u=v.estimate(parts)
        n=len(u)
        w=np.eye(n)
        step=1.e-5
        plus=v.fits(parts,1.+step*w)
        minus=v.fits(parts,1.-step*w)
        np.testing.assert_allclose((plus-minus)/(2.*step),u,rtol=1.e-6,atol=2.e-10)
        recombined=v.fits(parts,np.ones((1,n)))[0]
        np.testing.assert_allclose(recombined,b,atol=1.e-12)
        out[mode]=v.contrast(b)
        np.testing.assert_allclose(out[mode][v.NAMES.index('change')],b[7]-b[0],atol=1.e-12)
    np.testing.assert_allclose(out['net'],out['real']-out['random'],atol=1.e-12)
    np.testing.assert_allclose(out['net'][0],out['original'][0],atol=1.e-12)
    with pytest.raises(ValueError):
        v.fits(parts,np.zeros((1,n)))


def test_literal_centered_product():
    z=example()
    b,u=v.estimate(v.parts(z))
    for k in (0,7):
        weight=z['norm'][:,k,1:].sum()*.5
        mu=z['sky'][:,k,1:,0].sum(axis=(0,1))*.5/weight
        h=z['optical'][:,k,:,0].sum(axis=(0,1))
        raw=z['product'][:,k,:,0,0].sum()
        ref=(raw-h@v.al.TRACE@mu)/weight
        assert abs(ref-b[k,0,0])<1.e-13
