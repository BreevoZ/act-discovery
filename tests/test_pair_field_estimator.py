import numpy as np
import pytest
from actx import pair_field_estimator as m


def sample(seed=79):
    rng=np.random.default_rng(seed)
    q=rng.uniform(.1,1.,size=(10,3))
    y=rng.normal(size=(10,3,2,4,3))
    t=rng.normal(size=(10,3,3,5,2,3))
    x=rng.normal(size=(10,3,3,5,2,3,2,4,3))
    return q,y,t,x


def literal(data,coef):
    q,y,t,x=data
    n=.5*q[:,1:].sum()
    mean=.5*y[:,1:].sum(axis=(0,1))/n
    val=0.
    for i,j in np.ndindex(3,3):
        for g in range(len(q)):
            val+=coef[i,j]*(x[g,i,j]-t[g,i,j,...,None,None,None]*mean)
    return val.transpose(0,1,3,4,2,5)/n


@pytest.mark.parametrize('coef',[m.CROSS,m.D_ALL,m.R_ALL,m.LEFT,m.RIGHT,m.FULL])
def test_exact(coef):
    data=sample()
    val,u,loo=m.fit(data,coef)
    np.testing.assert_allclose(val,literal(data,coef),atol=1.e-13)
    for j in [0,6,9]:
        subset=[np.delete(x,j,axis=0) for x in data]
        np.testing.assert_allclose(loo[j],literal(subset,coef),atol=1.e-13)
        def moved(h):
            k=np.ones(len(data[0]))
            k[j]+=h
            return literal([x*m.expand(k,x) for x in data],coef)
        np.testing.assert_allclose((moved(1.e-4)-moved(-1.e-4))/2.e-4,u[j],atol=5.e-9,rtol=5.e-8)


def test_additive_offset_and_orientations():
    q,y,t,x=sample(117)
    shift=np.random.default_rng(647).normal(size=y.shape[2:])
    new=m.fit((q,y+q[:,:,None,None,None]*shift,t,x+t[...,None,None,None]*shift))
    data=(q,y,t,x)
    val=m.fit(data)
    for l,r in zip(val,new):
        np.testing.assert_allclose(l,r,atol=5.e-13)
    for i in range(3):
        left,right=m.fit(data,m.LEFT)[i],m.fit(data,m.RIGHT)[i]
        real,synthetic=m.fit(data,m.D_ALL)[i],m.fit(data,m.R_ALL)[i]
        np.testing.assert_allclose(.5*(left+right),val[i],atol=1.e-12)
        np.testing.assert_allclose(real-synthetic,val[i],atol=1.e-12)
    np.testing.assert_array_equal(m.CROSS.sum(axis=1),np.zeros(3))
    np.testing.assert_array_equal(m.CROSS.sum(axis=0),np.zeros(3))


def test_identical_lists():
    q,y,t,x=sample(234)
    data=[np.repeat(q[:,:1],3,axis=1),np.repeat(y[:,:1],3,axis=1)]
    for v in [t,x]:
        data.append(np.repeat(v[:,:1],3,axis=1))
    # Identical anchors cancel after subtraction even if neighbor catalogs differ.
    for v in m.fit(data):
        np.testing.assert_allclose(v,0.,atol=1.e-12)
    with pytest.raises(ValueError):
        m.fit((q,y,t,x[:,0]))
