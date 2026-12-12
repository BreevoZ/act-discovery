from itertools import permutations,product
import numpy as np
import pytest
from actx.class_graph import code,response,calculate,send
from actx.proximity import xyz
from actx.dual_radial import Radial,REMOTE,DISTANT


@pytest.mark.parametrize('n,m',[(6,3),(7,2),(7,3)])
def test_injection_exact(n,m):
    """Integrate all pairings and orientations, averaging the final uniform shuffles in classes."""
    rng=np.random.default_rng(8152+n*m)
    i,j=np.triu_indices(n,1)
    B=np.eye(n)[i]+np.eye(n)[j]
    s=np.where(np.arange(n)<m,-1.,1.)
    g=s[i]*s[j]
    V=code((s[i]>0).astype(int),(s[j]>0).astype(int))
    h,l=rng.normal(size=(len(i),2)).T.copy()
    for x in [h,l]:
        # Both arbitrary masks can be nonempty.
        mask=rng.random(len(i))>.14
        x[~mask]=0.
        x[mask]-=B[mask]@np.linalg.lstsq(B[mask],x[mask],rcond=None)[0]
    t=rng.uniform(-1.,1.,n)
    coeff=response([m,n-m],h@g,l@(t[i]*t[j]))
    dim=n*(n-3)//2
    p=np.array(list(permutations(range(n))))
    a,b=p[:,:m],p[:,m:2*m]
    weight=np.bincount(V,weights=h)/np.bincount(V)
    for eps in (0.,.15,.3,.5):
        prob=.5*(1.+eps*(t[a]-t[b]))
        exact=0.
        for choose in product([False,True],repeat=m):
            pick=np.where(choose,a,b)
            pos=np.zeros((len(p),n),int)
            pos[np.arange(len(p))[:,None],pick]=1
            pos[np.arange(len(p))[:,None],p[:,2*m:]]=1
            conditional=weight[code(pos[:,i],pos[:,j])]@l
            exact+=dim*np.mean(np.prod(np.where(choose,prob,1.-prob),axis=1)*conditional)
        np.testing.assert_allclose(exact,coeff*eps**2,atol=3.e-13)


def test_native_with_cuts():
    rng=np.random.default_rng(1728)
    n=56
    classes=np.c_[np.arange(n)%2,rng.integers(0,4,n),np.ones(n,int)]
    x=xyz(rng.uniform(0.,2.,n),rng.uniform(-.8,.8,n))
    z=rng.uniform(.5,.63,n)
    t=np.cos(2.*np.pi*z/.05)
    assign=np.c_[np.arange(n),send(classes[:,0]*2-1,t,.45,rng),rng.permutation(n)]
    edges=np.array([17.,42.,107.,np.inf])
    g=np.array([[1.,-1.,0.],[0.,1.,-1.]]).T
    v=calculate(x,z,classes,t,assign,g,edges)
    i,j=np.triu_indices(n,1)
    theta=np.arccos((x[i]*x[j]).sum(axis=1))*10800./np.pi
    ok=theta>=edges[0]
    B=np.eye(n)[i]+np.eye(n)[j]
    Z=np.eye(3)[np.searchsorted(edges,theta,side='right')-1]
    def solve(X):
        A=np.c_[Z,B,X][ok]
        b=np.vstack((g,np.zeros((A.shape[1]-len(g),2))))
        h=np.linalg.lstsq(A.T,b,rcond=None)[0]
        np.testing.assert_allclose(A.T@h,b,atol=1.e-12)
        y=np.zeros((len(i),len(g.T)))
        y[ok]=h
        return y
    original=solve(np.zeros((len(i),0)))
    R=Radial(z,None,np.ones(n),None,REMOTE,DISTANT)
    L=np.column_stack([R.weights(a[i],a[j]) for a in assign.T])
    for row,s in zip(v,classes.T):
        _,c=np.unique(code(s[i],s[j]),return_inverse=True)
        C=np.eye(c.max()+1)[c]
        h=solve(C)
        np.testing.assert_allclose(row['raw'],R.dim*original.T@L,atol=2.e-11)
        np.testing.assert_allclose(row['clean'],R.dim*h.T@L,atol=2.e-11)
        np.testing.assert_allclose(row['conditional'],R.dim*original.T@C@((C.T@L)/C.sum(axis=0)[:,None]),
                                   atol=2.e-11)
        np.testing.assert_allclose(row['protected_variance'],h.T@h*R.dim*R.norm[0,0],atol=1.e-10)
        if len(np.unique(s))==2:
            g0=(2*s[i]-1)*(2*s[j]-1)
            baseline=response(np.bincount(s),original.T@g0,L[:,0]@(t[i]*t[j]))
            np.testing.assert_allclose(row['predicted'],baseline,atol=1.e-10)

