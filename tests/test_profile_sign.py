import numpy as np
import pytest
from actx import profile_sign as s


def direct(a,h,phi):
    p=a.shape[-1]
    v=np.r_[np.cos(phi),-np.sin(phi)]
    u=np.kron(v[:,None],np.eye(p))
    m=h@u
    r=a.reshape(len(a),-1)@u
    return np.sum(m*(m@np.linalg.inv(r.T@r)),axis=1)


def test_bounds():
    rng=np.random.default_rng(215)
    a=rng.normal(size=(29,2,4))
    a[:,1]+=a[:,0]*1.7
    c,h,_=s.transform(a,130,77,False)
    for center in rng.uniform(0.,np.pi,11):
        frame=s.frame(c,center)
        d=.7/frame[-1]
        delta,lo,hi,q=s.enclosure(h,frame,d)
        for t in np.linspace(-d,d,25):
            y=direct(a,h,center+np.arctan(t))
            z=y-y[0]
            assert np.all(z>=lo-1.e-9) and np.all(z<=hi+1.e-9)
            if abs(t)<1.e-12:
                np.testing.assert_allclose(z,delta,atol=1.e-9)
                np.testing.assert_allclose(q,y[0],atol=1.e-9)


def test_maximum():
    rng=np.random.default_rng(433)
    for j in range(3):
        a=rng.normal(size=(9,2,3))
        a[:,1]+=[1.,.3,1.5]
        a[:,0]+=[j,0.,-.35*j]
        c,h,same=s.transform(a,2,1,True)
        assert len(h)==256 and same.sum()==1
        test=s.supremum(a,2,1,True,0)
        p=[]
        for angle in np.arange(4096)*np.pi/4096:
            v=direct(a,h,angle)
            p.append((v>=v[0]-1.e-12).mean())
        high=test['p_high']
        assert max(p)<=high
        assert test['p_low']<=max(p)+.008 and high-test['p_low']<.012
        for change in [a[:,::-1],a@rng.normal(size=(3,3)),a*np.array([.25,2.])[None,:,None]]:
            other=s.supremum(change,2,1,True,0)
            assert other['p_low']<=high and other['p_high']>=test['p_low']
        limited=s.supremum(a,2,1,True,0,max_nodes=4)
        assert limited['p_high']>=max(p)


def test_point():
    a=np.arange(1,9,dtype=float)
    out=s.point(a[:,None],2,1,True)
    assert out['p_high']==1/128
    with pytest.raises(ValueError):
        s.supremum(a.reshape(2,2,2),50,42)
