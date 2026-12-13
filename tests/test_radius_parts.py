import numpy as np
import pandas as pd
from actx import radius_parts as s


def setup(n=640):
    rng=np.random.default_rng(413)
    tab=pd.DataFrame(dict(chi=rng.uniform(1700,2050,n),kind=rng.integers(0,4,n),
           ra=rng.normal(size=n),dec=rng.normal(size=n)))
    t=rng.random(size=(n,3,9))
    t[:,:,0]=np.cumsum(rng.integers(3,8,size=(n,3)),axis=1)
    t[:,:,6]=rng.integers(0,3,size=(n,1))
    t[:,:,8]*=t[:,:,0]
    part=rng.normal(size=(n,3,4))
    part[:,0,0]=0.
    part[:,:,1:]*=s.l.HIGH
    x=rng.normal(size=(n,3,3))
    x[:,:,0]=part.sum(axis=-1)
    return tab,t,x,part


def test_operator():
    tab,t,x,part=setup()
    net,rank=s.adjusted(tab,t,x,part)
    for key in ['joint','shared']:
        y,k=s.r.residuals(tab,t,x,key)
        j=s.MODELS.index(key)
        np.testing.assert_allclose(net[:,j].sum(axis=-1),y,atol=1.e-10)
        np.testing.assert_array_equal(rank[j],k)
    np.testing.assert_allclose(net[:,0],part)
    u=np.random.default_rng(12).normal(size=(len(t),3,5,len(s.FIELDS)))
    cross=net.reshape(len(t),-1).T@np.einsum('nkbf,hb->nhfk',u,s.W).reshape(len(t),-1)
    a=cross.reshape(4,3,4,2,len(s.FIELDS),3).transpose(0,2,3,4,1,5)
    v=np.einsum('ngip,nkbf,hb->gphfik',net,u,s.W,optimize=True)
    np.testing.assert_allclose(v,a,atol=1.e-10)
