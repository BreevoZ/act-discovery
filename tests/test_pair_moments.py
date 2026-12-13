import itertools
import numpy as np
from actx import pair_moments as m
from actx import pair_geometry as g


def example(seed=648):
    rng=np.random.default_rng(seed)
    n=70
    b=7
    k=3
    a=22
    group=rng.integers(0,b,n)
    x=rng.integers(0,a,n)
    y=rng.normal(size=n)
    y+=.3*x
    wt=rng.uniform(.8,1.3,b)
    hist=np.stack([g.histogram(x[group==i],y[group==i],a) for i in range(b)])
    u,v=np.triu_indices(len(x),k=1)
    sel=group[u]==group[v]
    u,v=u[sel],v[sel]
    p=m.Pairs(group[u],rng.integers(0,k,len(u)),x[u],x[v],y[u],y[v],b,k,a)
    return p,hist,np.arange(b)%2,np.array([750.,2500.,125.]),wt


def direct(p,q,w):
    k,n=p.nang,p.nvel
    a=np.zeros((k,n,n))
    b=np.zeros_like(a)
    eye=np.eye(n)
    for i,j,y,z,angle,region in zip(p.first,p.second,p.y,p.z,p.angle,p.region):
        u,v=eye[i]-q[0],eye[j]-q[0]
        r,s=y*eye[i]-q[1],z*eye[j]-q[1]
        a[angle]+=w[region]*np.outer(u,v)
        b[angle]+=.5*w[region]*(np.outer(u,s)+np.outer(r,v))
    return [.5*(t+t.transpose(0,2,1)) for t in [a,b]]


def test_moment():
    p,hist,f,w,wt=example()
    q,_=m.joint_law(hist,wt)
    A,B=direct(p,q,wt)
    c,d=m.moment(p,q,wt)
    np.testing.assert_allclose(A,c,atol=1.e-13)
    np.testing.assert_allclose(B,d,atol=1.e-13)
    G=g.grid_matrix(w,p.nvel)
    np.testing.assert_allclose(m.transform(c,w),G@A@G.T,atol=1.e-13)


def test_cross_and_gradient():
    p,hist,f,w,wt=example()
    q,_=m.joint_law(hist,wt)
    G=g.grid_matrix(w,p.nvel)
    t,block,dx=m.contract(p,hist,f,w,wt)
    A,B=direct(p.select(f,0),q,wt)
    R,S=direct(p.select(f,1),q,wt)
    def L(a,b):
        return np.einsum('rij,sij->rs',a,G@b@G.T)
    target=np.stack([L(A,R),.5*(L(B,R)+L(A,S))])
    np.testing.assert_allclose(t,target,atol=1.e-11)
    for j in range(p.nreg):
        e=np.eye(p.nreg)[j]
        def step(h):
            return m.contract(p,hist,f,w,wt+h*e)[0]
        num=(step(.00001)-step(-.00001))/.00002
        np.testing.assert_allclose(num,block[j]+dx[j],atol=1.e-8)
        wt2=wt*(1.-e)
        a,b=direct(p.select(f,0),q,wt2)
        r,s=direct(p.select(f,1),q,wt2)
        test=np.stack([L(a,r),.5*(L(b,r)+L(a,s))])
        np.testing.assert_allclose(t-wt[j]*block[j],test,atol=1.e-11)


def test_splitting_coefficient_and_singleton():
    p,hist,f,w,wt=example()
    q,_=m.joint_law(hist,wt)
    G=g.grid_matrix(w,p.nvel)
    x=np.array([0,13,7,1,17,13,16,2])
    y=np.array([1.,-.6,3.,5.,-2.,10.,1.1,.24])
    e=np.eye(p.nvel)[x]
    c=e-q[0]
    d=y[:,None]*e-q[1]
    H=c@G@c.T
    D=.5*(d@G@c.T+c@G@d.T)
    def term(i,j,k,l):
        return np.array([H[i,k]*H[j,l],.5*(H[i,k]*D[j,l]+D[i,k]*H[j,l])])
    def splits(i,j,k,l):
        same=term(i,j,k,l)+term(i,j,l,k)
        alt=term(i,k,j,l)+term(i,k,l,j)
        rest=term(i,l,j,k)+term(i,l,k,j)
        return np.stack([same,alt,rest])
    a=[(0,1),(4,5),(1,3)]
    b=[(2,3),(6,7)]
    t=[(*u[::s],*v[::r]) for u,v,s,r in itertools.product(a,b,[-1,1],[-1,1])]
    total=np.mean([splits(*k) for k in t],axis=0)
    L=np.mean([term(*k) for k in t],axis=0)
    np.testing.assert_allclose(total,np.outer([2.,-1.,-1.],L),atol=1.e-15)
    # An independent categorical singleton cancels at a fixed other endpoint.
    z=np.eye(p.nvel)
    count=q[0]
    M=np.divide(q[1],count,out=np.zeros_like(count),where=count>0)
    C=z-count
    T=M[:,None]*z-q[1]
    np.testing.assert_allclose(count@(C@G@c.T),0.,atol=1.e-15)
    np.testing.assert_allclose(count@(T@G@c.T+C@G@d.T),0.,atol=1.e-15)
