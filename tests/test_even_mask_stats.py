import numpy as np
import pytest
from actx import even_mask_stats as m


def test_harmonics():
    theta=np.arange(24)*7.5
    co=m.harmonics(theta)
    angle=np.deg2rad(2*theta)
    y=3.3-2.1*np.cos(angle)+.1*np.sin(angle)
    for k,t in zip(['mean','cos2','sin2'],[3.3,-2.1,.1]):
        assert co[k]@y == pytest.approx(t)
    assert co['zero_minus_others']@y==pytest.approx(y[0]-y[1:].mean())
    with pytest.raises(ValueError):
        m.harmonics(theta[:-1])


def test_contrast_derivatives():
    rng=np.random.default_rng(1123)
    n,w,p=17,4,3
    info=np.zeros((n,w,2,len(m.d.META)))
    den=info[...,m.d.ID['exposure']]
    den[:]=rng.uniform(.3,1.,size=den.shape)
    den[1,:,0]=0.
    den[-1,1:,:]=0.
    score=den[...,None]*rng.normal(size=(n,w,2,p))
    theta,v,ok=m.differences(*m.solve(info,score))
    c=m.harmonics(180.*np.arange(w)/w)['zero_minus_others']
    target,x,use=m.contrast(theta,v,ok,c)
    assert np.all(use)
    for i in range(n):
        weight=np.ones(n)
        weight[i]+=1.e-6
        y=np.einsum('i,ijkp->jkp',weight,score)/np.einsum('i,ijk->jk',weight,den)[:,:,None]
        step=c@(y[:,1]-y[:,0])-target
        np.testing.assert_allclose(step*1.e6,x[i],atol=1.e-7)
    se,k=m.error(x,use,np.arange(n))
    np.testing.assert_allclose(se,x.std(axis=0,ddof=1)*np.sqrt(n))
    assert k==n
    with pytest.raises(ValueError):
        m.error(x,use,np.zeros(n))
    score[-1,-1,0]=2.
    with pytest.raises(ValueError):
        m.solve(info,score)
