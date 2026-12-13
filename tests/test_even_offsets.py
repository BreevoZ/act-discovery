import numpy as np
import pytest
from actx import even_offsets as s


def test_support_rule_and_cubic():
    mask=np.zeros((6,33),bool)
    mask[:,0]=True
    mask[0]=True
    mask[1,[1,2,5,6]]=True
    mask[2,[3,4,5,6]]=True
    mask[3,[3,4,5,6,7,8,9]]=True
    mask[4,[1,3,5,7,9]]=True
    mask[5,[11,12,15,16,21,22]]=True
    use,p=s.select(mask,'near')
    assert use.tolist()==[True,True,False,True,False,False]
    assert s.select(mask,'far')[0].tolist()==[True,False,False,False,False,True]
    assert s.select(mask,'five')[0].sum()==1
    x=np.r_[0,s.RA]/60.
    f=2.+3.*x+5.*x**2-7.*x**3
    cube=np.where(mask[:,:,None,None],np.broadcast_to(f[None,:,None,None],(6,33,2,4)),np.nan)
    y,cost=s.predict(cube[use],p[use],'near')
    np.testing.assert_allclose(y[:,3],2.,atol=1.e-12)
    assert np.all(y[:,1]>2.) and np.isclose(cost.max(),17./9.)
    t=.5*(f[2:11:2]-f[1:11:2])
    np.testing.assert_allclose(y[:,2,0,0],p[use]@t/p[use].sum(axis=1))
    z,_=s.predict(cube[:1],p[:1],'five')
    np.testing.assert_allclose(z[0,1:11,0,0],f[1:11])
    assert s.select(mask,'far')[1].shape==(6,11)
    with pytest.raises(ValueError):
        s.interpolate(p[[-1]],s.AMOUNTS[:5])


def test_every_legal_pattern():
    mask=np.ones((32,33),bool)
    mask[:,1:11:2]=(np.arange(32)[:,None]&(1<<np.arange(5)))>0
    valid,p=s.select(mask,'near')
    w=s.interpolate(p[valid],s.AMOUNTS[:5])
    assert np.all(w[~p[valid]]==0.)
    assert np.allclose(w.sum(axis=1),1.)
    assert np.allclose(w@s.AMOUNTS[:5]**2,0.,atol=1.e-10)
    assert np.all((w*w).sum(axis=1)<=17./9.+1.e-10)
