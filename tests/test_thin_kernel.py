import numpy as np
import pytest
from actx import thin_kernel as k


def toy(seed=5413):
    rng=np.random.default_rng(seed)
    shape=(196,218)
    n=17
    xy=np.c_[rng.uniform(62.,138.,n),rng.uniform(62.,122.,n)]
    xy[1]=xy[0]+[10.,-3.]
    chi=rng.uniform(2180.,2350.,n)
    chi[:4]=[2250.,2259.,2353.,2337.]
    flag=rng.choice([0,1,2],shape,p=[.05,.83,.12]).astype(np.uint8)
    patch=k.cell.Patch(xy,chi,-.19,flag,rng.normal(size=shape+(5,)))
    b=k.cell.rings(patch.measure())
    use=rng.choice([0.,1.],size=(n,4))
    use[:,0]=1.
    use[:,1]=-use[:,1]
    use[:2,1]=-1.
    use[4]=0.
    coef=k.profile(b,use)
    other=rng.uniform(-40.,218.,(25,2))
    pos=np.r_[xy[:8],other]
    distance=np.r_[chi[:8],rng.uniform(2122.,2400.,len(other))]
    m=len(distance)
    src=np.column_stack([pos,rng.integers(0,4,m),np.arange(m),rng.uniform(.2,4.,m),
                         distance,k.directions(patch,pos)])
    order=np.argsort(distance)
    rows=src[order]
    index=np.r_[np.argsort(order)[:8],np.full(n-8,-1)]
    labels=np.r_[np.zeros(8),rng.choice([1,2],n-8)]
    axis=np.column_stack([xy,k.directions(patch,xy),chi,rng.uniform(.6,1.6,n),
                          labels,index,rng.normal(size=(n,2))])
    return patch,rows,axis,use,coef


@pytest.mark.parametrize('mask',[True,False])
def test_pair_endpoints(mask):
    patch,src,a,use,b=toy()
    if not mask:
        use=abs(use)
    v=k.contract(patch,src,a,use,b)
    w=k.direct(patch,src,a,use,b)
    for q,t in zip(v,w):
        np.testing.assert_allclose(q,t,atol=3.e-10,rtol=1.e-9)
    assert np.all(v[2][:,:2].sum(axis=0)>0.)
    assert abs(v[1][:,0]).max()>0. and abs(v[1][:,1]).max()>0.
    np.testing.assert_allclose(v[1][:,0,...,:3],0.,atol=2.e-12)


def test_source_sum():
    patch,src,*_=toy(2828)
    plane=patch.values.copy()
    plane[patch.flag==0]=0.
    got=k.sky_sum(patch,src,plane)
    expected=k.explicit_aperture(patch,src,plane)
    np.testing.assert_allclose(got,expected,atol=1.e-10)
    np.testing.assert_allclose(k.sky_sum(patch,src,plane[:,:,:2]),expected[:,:,:2],atol=1.e-10)
    with pytest.raises(ArithmeticError):
        k.sky_sum(patch,src[::-1],plane)


def test_dimensions():
    patch,src,a,use,b=toy()
    with pytest.raises(ValueError):
        k.contract(patch,src[:,:7],a,use,b)
    with pytest.raises(ValueError):
        k.contract(patch,src,a,use,b[:,0])
    with pytest.raises(ArithmeticError):
        k.contract(patch,src,a,use*2.,b)
    with pytest.raises(ValueError):
        k.sky_sum(patch,src,patch.values[0])


def test_three_arcminute_hole():
    patch,src,a,_,_=toy()
    # Pure declination offsets of 1.6, 2.999, 3.001 and 6 arcmin.
    x,y=patch.pos[0]
    angles=np.array([1.6,2.999,3.001,6.])
    xy=np.c_[np.full(4,x),y+angles*2.]
    b=src[:4].copy()
    b[:,:2]=xy
    b[:,5]=a[0,5]+3.
    b[:,6:]=k.directions(patch,xy)
    v=a[:1].copy()
    v[:,7]=1.
    v[:,8]=-1.
    use=np.ones((1,1))
    coef=k.profile(k.cell.rings(patch.measure(indices=np.array([0]))),use)
    got=k.contract(patch,b,v,use,coef)
    np.testing.assert_array_equal(got[2][0,:2],[2.,0.])
    assert not got[0][:2].any()
    assert np.all((abs(got[0][2:,0,1])>0.).any(axis=1))
