from itertools import permutations
import numpy as np
import pytest
from actx.proximity import accumulate,radial_sums,rejected,kernel,Projection,ARCMIN,xyz


def test_boundary_sums():
    t=np.repeat([0.,.1,.12,.4,.5],32)
    z=np.array([.0,.1,.2,.5,.6,.65])
    w=np.arange(len(t))+1.
    cuts=np.array([.001,.02,.1,.3,.4,.5])
    v=radial_sums(z,t,w,cuts)
    np.testing.assert_equal(v,np.stack([(abs(z[:,None]-t)<c)@w for c in cuts],axis=1))


@pytest.mark.parametrize('cross',[False,True])
def test_angular_and_radial_moments(cross):
    rng=np.random.default_rng(563)
    def sample(pos):
        n=len(pos)
        y=xyz(np.array(pos),np.zeros(n))
        z=np.arange(n)*.01
        w=rng.uniform(.2,1.9,size=(n,2))
        return np.c_[y,z,w/w.mean(axis=0)]
    x=sample([.1,.11,1.6,1.95,2.6])
    y=sample([.1,1.7,1.9,2.5]) if cross else None
    b=y if cross else x
    edges=np.array([3.,30.,np.inf])
    cuts=np.array([.003,.01,.025])
    ranges=[(0.,.003),(0.,.01),(.01,.025)]
    D,U,H=accumulate(x,y,edges,cuts)
    bad=rejected(x[:,:3],None if not cross else y[:,:3])
    P=Projection(D,bad,len(x) if cross else None)
    g=np.array([1.,-1.])
    z,v=P.weights(g)
    n=len(x)
    i,j=np.indices((n,len(b))).reshape(2,-1) if cross else np.triu_indices(n,1)
    theta=2.*np.arcsin(np.linalg.norm(x[i,:3]-b[j,:3],axis=1)/2.)/ARCMIN
    ok=theta>=3.
    i,j=i[ok],j[ok]
    w=z[(theta[ok]>=30.).astype(int)]-v[i]-v[j+(n if cross else 0)]
    k2=g@z
    for power in [0,1]:
        s,var,base=kernel(x,y,U,H,P,power,cuts,ranges)
        r=x[:,4+power]
        u=b[:,4+power]
        delta=np.abs(x[:,None,3]-b[None,:,3])
        for t,(lo,hi) in enumerate(ranges):
            k=((delta>=lo)&(delta<hi)).astype(float)
            pi=r@k@u/r.sum()/u.sum()
            J=r[:,None]*u*(k-(k@u/u.sum())[:,None]-r@k/r.sum()+pi)
            np.testing.assert_allclose(base[t],pi,atol=1.e-11)
            np.testing.assert_allclose(z@s[:,t],w@J[i,j],atol=1.e-10)
            out=[]
            for ix in permutations(range(n)):
                if cross:
                    for iy in permutations(range(len(b))):
                        out.append(w@J[np.asarray(ix)[i],np.asarray(iy)[j]])
                else:
                    out.append(w@J[np.asarray(ix)[i],np.asarray(ix)[j]])
            np.testing.assert_allclose([np.mean(out),np.var(out)],[0.,var[t]*k2],atol=1.e-11)


def test_constant_kernel():
    from actx.proximity import process,INTERVALS
    rng=np.random.default_rng(784)
    n=200
    x=np.column_stack([xyz(rng.uniform(0,4,n),rng.uniform(0,4,n)),
                       rng.uniform(.6,.751,n),rng.uniform(.1,1.7,(n,2))])
    r=process(x,None)
    j=INTERVALS.index((0.,.16))
    np.testing.assert_equal(r['noise'][:,j],0.)
    np.testing.assert_equal(r['score'][:,:,j],0.)
