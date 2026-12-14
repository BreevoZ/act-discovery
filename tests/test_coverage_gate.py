import numpy as np
import pandas as pd
import pytest
from actx import coverage_gate as g

c=g.c


def test_mask_lattice():
    rng=np.random.default_rng(779)
    shape=(275,320)
    masks=[1.-(rng.random(shape)<.02).astype(float)]
    masks.extend([128+(rng.random(shape)<.031).astype(np.uint8) for _ in range(2)])
    x0=-32
    f,s,i=g.failures(masks,0,274,x0,258)
    flag=(~(f|s|i)).astype(np.uint8)
    flag[(flag==1)&(rng.random(flag.shape)<.5)]=2
    pos=np.array([[132.4,127.8],[111.7,165.9],[127.2,134.5]])
    patch=c.Patch(pos,np.array([1100.,1587.,1901.]),-.3,flag,
        np.zeros(flag.shape+(5,)),(0,x0))
    geo=g.encode(patch,masks)
    sky=c.rings(patch.measure())
    out=c.rings(geo.measure())
    loss,err=g.unions(out,sky)
    assert err<2.e-13
    for h,name in enumerate(g.FRACTIONS,1):
        label=np.zeros_like(flag)
        for bit,mask in enumerate([f,s,i]):
            if h&(1<<bit):
                label[mask]=1
        check=g.replace(patch,flag=label)
        dist=c.rings(np.stack([check.brute(j) for j in range(3)]))
        np.testing.assert_allclose(loss[...,h-1],dist[...,1]/dist[...,0],atol=1.e-12)
    out[0,0,1,10]+=1.e-12
    with pytest.raises(ArithmeticError):
        g.unions(out,sky)


def test_support_and_ties():
    frac=np.array([.97,.8,.95,.949,.79999])
    a=np.zeros((len(frac),1,1,2))
    a[...,0]=1.
    a[:,0,0,1]=frac
    loss=np.broadcast_to(1.-a[...,1:],(len(a),1,1,7)).copy()
    flags,ties=g.gates(loss,a)
    assert (ties==1).all()
    np.testing.assert_array_equal(flags[:,0],[1,1,1,1,0])
    np.testing.assert_array_equal(flags[:,-1],[1,0,1,0,0])
    assert flags[2].all()
    loss[0,0,0,3]=.051
    with pytest.raises(ArithmeticError):
        g.gates(loss,a)


def test_balance():
    # Last redshift bin has no reference. Other bins differ in random survival.
    meta=pd.DataFrame(dict(q=[1.,1.,3.,1.,2.,3.,1.,1.],z=[.455]*4+[.502]*3+[.602],
         kind=1,list_id=[0,1,2,0,0,2,1,0]))
    flags=np.ones((8,8),bool)
    flags[[1,3,6],7]=False
    v=g.balance(meta,flags,np.ones(len(meta),bool))
    np.testing.assert_allclose(v[:,g.DESIGNS.index('compose')],[.75]*7+[0.])
    np.testing.assert_allclose(v[:,g.DESIGNS.index('separate')],[.5,0,1,.5,1,1,0,1])
    f=g.balance(meta,flags,np.arange(len(meta))<2)
    np.testing.assert_array_equal(f[2:],0.)
    np.testing.assert_array_equal(f[:,g.DESIGNS.index('cell')],0.)
    assert f[0,-1]==1.
    with pytest.raises(ValueError):
        g.balance(meta,flags,np.zeros(3,bool))


def test_source_veto_radius_and_belt():
    h=dict(CRPIX2=50.,NAXIS2=100)
    masks=[np.ones((101,150))]+[np.full((101,150),128,np.uint8) for _ in range(2)]
    masks[0][50,28]=0.
    masks[1][50,149]=129
    masks[2][16,0]=129
    xy=np.array([[0.,49.],[29.,49.],[0.,5.3],[0.,4.9],[0.,110.]]).T
    tags=g.proximity(h,masks,xy)
    np.testing.assert_array_equal(tags,[[1,0,0],[0,0,0],[0,1,1],[0,0,1],[0,0,1]])
    with pytest.raises(ValueError):
        g.proximity(h,masks,xy,0.)
