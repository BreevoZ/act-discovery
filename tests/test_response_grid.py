import numpy as np
import pytest
from scipy.integrate import quad
from actx import linear
from actx.proximity import xyz
from actx.response_grid import dims,DS,DT,FINE,EDGES,ARCMIN,FILTERS,Radial,REMOTE,DISTANT,sweep
from actx.response_predict import combine,prediction,coordinates


def test_growth_and_geometry():
    for z in (.3,.9,1.5):
        result=quad(lambda t:linear.C/linear.hubble(t),0.,z)[0]
        np.testing.assert_allclose(linear.radial()(z),result,rtol=1.e-12)
        D,f=linear.growth(z)
        # Growing mode by direct integration in scale factor.
        def integral(u):
            return quad(lambda a:a**1.5/(linear.MATTER+(1.-linear.MATTER)*a**3)**1.5,
                        0.,1./(1.+u),epsabs=1.e-11)[0]*linear.hubble(u)
        np.testing.assert_allclose(D,integral(z)/integral(1.),rtol=1.e-10)
        assert .4<f<1.
    r=np.array([.25,.46])
    t=np.array([.02,-.04])
    theta=np.array([.01,.02])
    s,c,_,_,_=linear.geometry(theta,r,t)
    u,v=[linear.position(r+k*t)[0] for k in [-.5,.5]]
    np.testing.assert_allclose(s*s,u*u+v*v-2*u*v*np.cos(theta[:,None]))
    np.testing.assert_allclose(s*np.sqrt(c),abs(u-v)*np.cos(theta[:,None]/2.))


@pytest.fixture
def gaussian(monkeypatch):
    monkeypatch.setattr(linear,'power',lambda k:np.exp(-k*k))
    linear.hankel.cache_clear()
    yield
    linear.hankel.cache_clear()


def test_linear_normalization(gaussian):
    s=np.array([1.,3.,7.,15.,60.])
    sigma=2.
    a=1.+sigma**2/2.
    np.testing.assert_allclose(linear.hankel(sigma,0)(s),np.exp(-s*s/(4.*a))/(4.*np.pi*a)**1.5,atol=1.e-9)
    for ell in [0,2,4]:
        np.testing.assert_allclose(linear.hankel(sigma,ell)(s),linear.integral(s,sigma,ell),atol=1.e-9)


@pytest.mark.parametrize('cross',[False,True])
def test_grid(cross):
    rng=np.random.default_rng(12012)
    def points(n):
        return np.c_[xyz(rng.uniform(0.,2.,n),rng.uniform(-1.,1.,n)),
                     rng.uniform(.591,.739,n),rng.uniform(.3,1.5,n),np.ones(n)]
    x=points(175)
    y=points(153) if cross else x
    low=(.8,1.1)
    H,L,var,error=sweep(x,y if cross else None,low)
    n,m=len(x),len(y)
    i,j=np.indices((n,m)).reshape(2,-1) if cross else np.triu_indices(n,1)
    theta=np.arccos(np.clip((x[i,:3]*y[j,:3]).sum(axis=1),-1.,1.))/ARCMIN
    valid=theta>=3.
    bb=np.searchsorted(EDGES,theta[valid],side='right')-1
    fine=np.searchsorted(FINE,theta[valid],side='right')-1
    U=np.eye(n+m if cross else n)
    pairs=U[i[valid]]+U[j[valid]+(n if cross else 0)]
    E=np.c_[np.eye(len(EDGES)-1)[bb],pairs]
    g=np.vstack([FILTERS,np.zeros((len(U),FILTERS.shape[1]))])
    h=E@np.linalg.lstsq(E.T@E,g,rcond=None)[0]
    ref=np.zeros_like(H)
    np.add.at(ref,fine,h)
    np.testing.assert_allclose(ref,H,atol=1.e-10)
    for b in [0,1]:
        Q=Radial(x[:,3],y[:,3] if cross else None,x[:,4+b],y[:,4+b] if cross else None,REMOTE,DISTANT)
        ell=Q.weights(i,j)[:,0]
        gap=y[j,3]-x[i,3]
        offset,nt,ns=dims(low)
        bins=(np.asarray((gap<0.)&cross,int),(abs(gap)*DS).astype(int),
              ((x[i,3]+y[j,3])*(DT/2.)).astype(int)-offset)
        ref=np.zeros_like(L[...,b])
        np.add.at(ref,bins,ell)
        np.testing.assert_allclose(ref,L[...,b],atol=1.e-12)
        np.testing.assert_allclose(var[b],Q.dim*(h*h).sum(axis=0)*(ell@ell))
    assert max(error)<1.e-10


def test_unequal_redshift_orientation(gaussian):
    rng=np.random.default_rng(911)
    h=rng.normal(size=(4,len(FINE)-1,3))
    h[:,-1]=0.
    l=rng.normal(size=(4,9,2))
    f=dict(gap=rng.uniform(-.07,.07,9),midpoint=rng.uniform(.615,.7,9),
           angular=h,radial=l)
    theta,mid,gap=coordinates(f,'fine')
    v=linear.model(theta,mid,gap,2.,1.2)
    check=np.einsum('ij,ria,rjw->rwa',v,h,l)
    np.testing.assert_allclose(check,combine(prediction(f),0,1),atol=1.e-12)
    np.testing.assert_allclose(v,linear.model(theta,mid,-gap,1.2,2.))

