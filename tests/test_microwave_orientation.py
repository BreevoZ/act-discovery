import numpy as np
from actx import microwave_orientation as o


def test_orientation_sky_boundaries():
    code=o.rs.sky_blocks(np.array([8.,73.,222.,1.]),np.array([-2.,15.,-22.,-10.]))
    _,_,sign,clear=o.geometry(code)
    np.testing.assert_array_equal(sign,[[1,1],[-1,1],[1,-1],[1,-1]])
    assert not clear[0,0] and not clear[0,1]


def test_explicit_averages_and_gradient_cancellation():
    blocks=o.rs.sky_blocks(np.array([72.,230.]),np.array([15.,-13.]))
    rows=[]
    values=[]
    for i,block in enumerate(blocks):
        for flag in [0,1]:
            for x in range(3):
                for y in range(3):
                    n=2+x+y+flag
                    rows.append([block,x,y,flag])
                    axis=np.array([x,y])
                    # Unsigned gradient with common sky term, asymmetric signal on B only.
                    z=np.zeros(2)
                    if 1 not in axis:
                        z=o.a.offsets(axis)*(2.-flag)+(1.-flag)*np.array([-1.,1.])*(-1.)**i
                    values.append((n,(z+4.*i+7.+flag)*n))
    count=np.array([v[0] for v in values])
    t=o.orient(np.asarray(rows),count,np.stack([v[1] for v in values])[...,None])
    for name,goal in [('miss',2.),('hit',0.),('interaction',2.)]:
        code,w,y=o.matched(t,name,True)
        np.testing.assert_allclose((y[:,:,0,0]-y[:,:,1,0])/w,goal,atol=1.e-12)
    code,w,y=o.matched(t,'interaction')
    _,_,sign,_=o.geometry(code)
    np.testing.assert_allclose((y[:,:,0,0]-y[:,:,1,0])/w,2.-2.*sign)


def test_unequal_signs_and_coverage():
    rng=np.random.default_rng(91)
    n=rng.integers(0,9,size=(40,2,3)).astype(float)
    f=rng.normal(size=(40,2,3,6))*n[...,None]
    out=o.decomposition(n,f)
    ratio=(f[:,:,:2].sum(axis=(0,2))/n[:,:,:2].sum(axis=(0,2))[:,None]).mean(axis=0)
    np.testing.assert_allclose(out['pooled'][0],ratio)
    np.testing.assert_allclose(out['change'],out['support']+out['geography']+out['imbalance'])
