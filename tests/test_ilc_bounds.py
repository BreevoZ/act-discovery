import numpy as np
import pytest
from actx.ilc_bounds import conditional,ratio,limits
from actx.ilc_gram import restrictions
from actx.ilc_cmb import synthesize,amplitude


def test_completion():
    rng=np.random.default_rng(736)
    for d in range(2,8):
        A=rng.normal(size=(12,d,d))
        V=A@A.swapaxes(-2,-1)+.1*np.eye(d)
        f=rng.normal(size=d)
        f[0]=1.
        z=conditional(V,0,f,d-1)
        val=f@np.linalg.inv(V)@f*V[:,0,0]
        np.testing.assert_allclose(ratio(f[-1],z),val,rtol=1.e-12)
        lo,hi=limits(z,val)
        np.testing.assert_allclose(np.minimum(abs(f[-1]-lo),abs(f[-1]-hi)),0.,atol=1.e-11)
        assert np.min(z[1])>=1.-1.e-10
        with pytest.raises(ValueError):
            conditional(V,0,f,0)


def test_sections():
    rng=np.random.default_rng(342)
    for k in range(30):
        t=rng.normal(size=(3,5))
        V=t@t.T
        p,p0,take=restrictions(V,{0:(1.,1.),1:(1.,1.)},2)
        coeff=conditional(V,0,np.ones(3),2)
        np.testing.assert_allclose(p,V[0,0]/coeff[1])
        np.testing.assert_allclose(p0,V[0,0]/ratio(0.,coeff))
        np.testing.assert_allclose(take(p/1.1),limits(coeff,1.1*coeff[1]),rtol=2.e-11)
        assert np.isnan(take(1.1*p)[0])
        p,p0,take=restrictions(V,{0:(.8,1.2),1:(.8,1.2)},2)
        assert p>=p0-1.e-11
        a,b=take(p0*.999)
        assert a<=0.<=b
        # Direct grid of the quadratic inequality at interior or boundary temperature gains.
        h=np.meshgrid(*[np.linspace(.8,1.2,51)]*2)
        z=np.stack(h,axis=-1).reshape(-1,2)
        K=np.linalg.inv(V)
        r=1./(.8*p)
        u=z@K[:2,2]
        s=((r-np.einsum('ij,jk,ik->i',z,K[:2,:2],z))*K[2,2]+u*u)
        g=s>=0.
        x=(-u[g]-np.sqrt(s[g]))/K[2,2]
        y=(-u[g]+np.sqrt(s[g]))/K[2,2]
        lo,hi=take(.8*p)
        assert len(x) and lo<=x.min()+1.e-10 and hi>=y.max()-1.e-10
        np.testing.assert_allclose([lo,hi],[x.min(),y.max()],atol=3.e-3)


def test_flat_cmb_amplitude():
    # Dependence on map pixels and conjugate pairs checked independently of generated spectra.
    from unittest.mock import patch
    rng=np.random.default_rng(501)
    n=150
    from actx.ilc_cov import DELTA
    amplitude.cache_clear()
    try:
        with patch('actx.ilc_cmb.sky_power',lambda l: np.full_like(l,DELTA**2)):
            sample=np.stack([synthesize(rng,n,0.,n) for i in range(30)])
            assert abs(sample.var()-1.)<.01
    finally:
        amplitude.cache_clear()



def test_prewhiten():
    from actx.ilc_window import laplace,inverse,prewhiten
    from actx.ilc_cov import taper
    from scipy.ndimage import binary_erosion
    n=96
    assert not laplace(np.ones((n,n)),15.).any()
    y,x=np.indices((n,n))
    v=np.cos(2*np.pi*(8*x+6*y)/n)
    D=inverse(n,15.).reshape(n,-1)
    np.testing.assert_allclose(laplace(v,15.)*D[6,8],v,atol=2.e-13)
    valid=np.ones((n,n),bool)
    valid[31:38,46:49]=False
    w=taper(binary_erosion(valid))
    u=v.copy()
    u[~valid]=1.e10
    np.testing.assert_equal(prewhiten(u[None],w,15.),prewhiten(v[None],w,15.))



def test_mixture():
    from actx.ilc_mixture import kernel,replicate,CASES,COLUMNS,counterexample,cov,ilc,a,b
    rng=np.random.default_rng(678)
    y=kernel(np.linspace(-1.,1.,128))
    np.testing.assert_allclose(y.sum(axis=1),1.)
    x=rng.normal(size=(5,128,5))
    C=cov(x,y)
    for i in range(len(x)):
        for h in range(2):
            np.testing.assert_allclose(C[i,h],(x[i].T*y[:,h])@x[i]/y[:,h].sum(),atol=2.e-15)
    w=ilc(C)
    np.testing.assert_allclose(w[...,0,:]@b,1.)
    np.testing.assert_allclose(w[...,1,:]@a,1.)
    np.testing.assert_allclose(w[...,2,:]@b,1.)
    np.testing.assert_allclose(w[...,2,:]@a,0.,atol=2.e-14)
    v=dict(zip(COLUMNS,replicate(CASES[0],rng)))
    np.testing.assert_allclose(v['q_fit'],v['q_injected'],atol=2.e-10)
    np.testing.assert_allclose(v['p_fit'],v['p_injected'],atol=2.e-10)
    d=counterexample().iloc[-1]
    assert d.q_true==0. and d.q<-.29 and d.residual<1.e-8 and d.R_zero>1.e7

