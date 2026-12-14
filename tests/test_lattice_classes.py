import numpy as np
from actx import lattice_classes as a


def test_discrete_mixture():
    counts=0
    for f,v in [(.21,[.5,0.,.5]),(.32,[.4,.2,.4]),(.47,[1/3]*3)]:
        counts=counts+f*np.outer(v,v)
    y,x=np.indices((3,3)).reshape(2,-1)
    vec=a.vector(x,y,np.zeros(9),np.zeros(9))
    result=dict(zip(a.NAMES,a.summary(counts.ravel()@vec)))
    for k,v in [('f2',.21),('f5',.32),('free',.47),('excess_q5',.21*.15)]:
        np.testing.assert_allclose(result[k],v,atol=1.e-13)
    assert result['cov']>0.


def test_orientation():
    x=np.array([2,0,1,1,2,0])
    y=np.array([0,2,1,1,2,0])
    v=a.vector(x,y,np.where(x==2,20.,320.),np.where(y==2,-10.,0.))
    assert np.all(v[[0,1,4,5],4:]==1)
    assert np.all(v[[2,3],4:]==0)
    assert a.summary(v.sum(axis=0))[0]==0.


def test_convolution_wrap_and_width():
    rng=np.random.default_rng(277373)
    w=rng.integers(0,8,(32,7))
    u=np.array([0,2,8,91,95,44])
    y=np.array([7,3,6,12,16,27])
    z=np.zeros((3,3),int)
    for i,k in zip(u,y):
        for j,t in enumerate(w[k]):
            for m in range(i-t,i+t+1):
                z[(k+j-3)%3,(m%96)%3]+=1
    np.testing.assert_array_equal(a.histogram(u,y,w),z)

def test_realign_preserves_integer_cells():
    u=np.arange(60)
    table=dict(classes=[],cells=[])
    a.describe(table,'synthetic','grid',u,u,6.*u,u-30.)
    assert sum(t['count'] for t in table['cells'] if t['mode']=='aligned')==60
