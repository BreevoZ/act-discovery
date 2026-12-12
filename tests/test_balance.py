import numpy as np
import pandas as pd
from actx.balance import Design,fit_tilt,joint,build
from actx.matched_rank import Contrast


def setup():
    r=np.random.default_rng(176)
    n=1800
    b=np.repeat(np.arange(20),90)
    i=np.arange(0,n,2)
    j=i+1
    X=r.normal(size=(n,3))
    X[i,2]+=.8
    w=r.uniform(.1,1.,len(i))
    y=pd.DataFrame(X**2+X@r.normal(size=(3,3)),columns=list('abc'))
    return b,i,j,X,w,y


def test_exact_balance_and_gradient():
    b,i,j,X,w,y=setup()
    z=Design(b,i,j,w,np.column_stack([X,X[:,1],np.zeros(len(X))]))
    assert z.meta['terms']==3 and z.meta['max_bias']<1.e-9
    f=z.evaluate(y)
    u=z.u
    np.testing.assert_allclose(f.mean,u@(y.values[i]-y.values[j]),atol=1.e-12)
    delta=1.e-4
    for t in range(20):
        dx=delta*(b[i]==t)
        a,c=[Design(b,i,j,w*(1.+x),X).evaluate(y) for x in [dx,-dx]]
        np.testing.assert_allclose((a.mean-c.mean)/(2.*delta),f.scores[t],atol=2.e-9)


def test_known_two_type_solution():
    d=np.array([[-1.],[-1.],[2.]])
    w=np.array([.1,.2,.7])
    u,z,steps=fit_tilt(w,d)
    np.testing.assert_allclose(u,[2./9.,4./9.,1./3.],atol=1.e-10)


def test_raw_and_rank():
    b,i,j,X,w,y=setup()
    a=pd.DataFrame(dict(ra=b*16.,dec=np.zeros(len(b)),z=.75+X[:,1]*.001,
                   source=1,Ngal=6,logM=X[:,0],bcg=X[:,2]+11.3))
    both=[]
    for key in ['logM','bcg']:
        q=build(a,key,'raw').evaluate(y)
        m=Contrast(a,key).evaluate(y)
        np.testing.assert_allclose(q.cov,m.cov,atol=1.e-13)
        np.testing.assert_allclose(q.mean,m.mean,atol=1.e-13)
        both.append(q)
    v,s,c=joint(both,['a','c'])
    np.testing.assert_allclose(v[:,0],both[0].mean[[0,2]])
    np.testing.assert_allclose(s[:,:,1],both[1].scores[:,[0,2]])

