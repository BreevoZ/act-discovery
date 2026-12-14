import numpy as np
import pytest
from actx import bearing_caps as g

S=g.STEP


def compare(mask,d0,q,tag=g.TAG):
    p,u=g.integrate(mask,d0,q,tag)
    expected=np.stack([g.reference(mask,d0,x,tag) for x in q])
    np.testing.assert_allclose(p,expected[:,0],atol=5.e-10,rtol=1.e-11)
    np.testing.assert_array_equal(u,expected[:,1])
    return p


@pytest.mark.parametrize('latitude',[-.75,0.,.86])
def test_edges(latitude):
    rng=np.random.default_rng(646)
    mask=np.zeros((215,215),np.uint8)
    yy,xx=np.indices(mask.shape)
    mask|=2
    mask[:,85:130]|=4
    mask[30:130,40:147]|=8
    mask[98,106]|=16
    mask[np.hypot(yy-100,xx-110)<32]|=32
    mask[rng.random(mask.shape)<.012]|=64
    mask[88:107,105:108]|=1
    q=rng.uniform([90,90,4*S,-np.pi],[120,120,45*S,np.pi],(19,4))
    q[:5,-1]=[np.pi,-np.pi,0.,1.,-1.]
    p=compare(mask,latitude,q)
    assert np.all(p[:,1]==1.) and np.any((p[:,0]<1.)&(p[:,0]>0.))


def test_inner_and_outer():
    mask=np.zeros((196,196),np.uint8)
    mask[39:152,39:152]=5
    q=np.array([[98.,98.,32*S,1.],[98.,100.,4*S,-1.],[95.,99.,53*S,0.]])
    p=compare(mask,-98*S,q)
    np.testing.assert_array_equal(p,np.broadcast_to([1.,0.,1.,0.,0.,0.,0.],p.shape))
    with pytest.raises(ArithmeticError):
        g.integrate(mask,0.,[[1.,3.,6*S,0.]])
    with pytest.raises(ArithmeticError):
        g.integrate(mask,0.,[[44.,41.,6*S,4.]])


def test_one_disk():
    # Exact circular triangle, and a single point behind a wide cap.
    mask=np.zeros((160,160),np.uint8)
    mask[80,99]=1
    r=18.7*S
    phi=np.arccos((np.cos(10*S)-np.cos(r)*np.cos(19*S))/(np.sin(r)*np.sin(19*S)))
    q=[[80,80,r,phi-.01],[80,80,r,phi+.01],[99,80,6*S,.2],[99,80,12*S,.1]]
    p,hit=g.integrate(mask,-80*S,q)
    np.testing.assert_allclose(p[:,0],[phi/np.pi,phi/np.pi,1.,0.],atol=1.e-9)
    np.testing.assert_array_equal(hit[:,0],[1,0,1,0])


def test_mixed_density_and_long_gaps():
    rng=np.random.default_rng(4451)
    mask=np.zeros((280,280),np.uint8)
    for k,bit in enumerate(g.BITS):
        u=rng.random((70,70))<.06*(k+1)
        mask[u.repeat(4,axis=1).repeat(4,axis=0)]|=bit
    q=rng.uniform([123,123,6*S,-np.pi],[142,142,90*S,np.pi],(32,4))
    compare(mask,-.48,q,tag=3.4*S)
