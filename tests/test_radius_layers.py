import numpy as np
import pytest
from actx import radius_layers as l,radius_layer_sim as sim


@pytest.mark.parametrize('law',sim.LAWS)
@pytest.mark.parametrize('counts',sim.COUNT+[(5,1,0),(2,2,2)])
def test_allocation(law,counts):
    part,pred,err=sim.example(np.random.default_rng(713),counts,law,100)
    np.testing.assert_equal(part[:,0,0],0.)
    assert (part[:,:,1:][:,~l.HIGH]==0.).all()
    for j,n in enumerate(counts):
        if n<2:
            np.testing.assert_equal(part[:,:,j+1],0.)
            np.testing.assert_equal(pred[:,:,j],0.)
    assert err.max()<1.e-11


def score(lists):
    t=np.zeros((1,3,9))
    rows=[]
    for k,v in enumerate(lists):
        rows.extend(k+np.asarray(v))
        y=np.array(rows)/(k+1)
        t[0,k,0],t[0,k,1],t[0,k,3]=len(y),y.mean(),len(y)*y.var()
    n=t[:,:,0].astype(int)
    m,v=l.reference(n,n*t[:,:,1])
    return l.allocate(t,np.ones((1,3)),(t[:,:,3]-m)/np.sqrt(v))[0]


def test_form():
    x=score([[.1,.2,.3],[.2,.8],[.1,.6,.8]])
    y=score([[.1,.2,.3],[.4,.6],[.1,.6,.8]])
    np.testing.assert_allclose(x[:,:,[0,1,3]],y[:,:,[0,1,3]],atol=1.e-12)
    assert np.all(x[:,1:,2]>y[:,1:,2])
    z=score([[.7,.8,.9],[.2,.8],[.1,.6,.8]])
    assert abs(x[0,1,0]-z[0,1,0])>.05


def test_invalid():
    a=np.zeros((5,3,9))
    a[:,:,0]=[3,2,3]
    with pytest.raises(ValueError):
        l.to_layers(a,np.ones((5,3)))
    with pytest.raises(ValueError):
        l.widths(np.array([20000.]))
