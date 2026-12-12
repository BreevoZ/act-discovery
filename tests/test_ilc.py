import numpy as np
from actx.ilc_cov import operators,spectra,taper,coords,transform,validity
from actx.ilc_test import fit,error


def test_spectra_normalization():
    rng=np.random.default_rng(713)
    for n in (63,64):
        a=rng.standard_normal((5,n,n))
        w=taper(rng.random((n,n))>.02)
        z,_=coords(n)
        # Add independent planar fields. Only the residual should enter.
        u=transform(a,w)
        ix,x=operators(n,13.)
        direct=((u*x)@u.T.conj()).real
        y=w.ravel()
        g=a.reshape(5,-1)
        residual=g.T-z.T@np.linalg.lstsq(z.T*np.sqrt(y[:,None]),g.T*np.sqrt(y[:,None]),rcond=None)[0]
        np.testing.assert_allclose(direct,(residual.T*y**2)@residual/(y@y),atol=2.e-15)
        c=spectra(a,w,13.)
        b=a+(rng.standard_normal((5,3))@z).reshape(a.shape)
        np.testing.assert_allclose(spectra(b,w,13.),c,atol=2.e-15)
        take=ix%35<34
        np.testing.assert_allclose(c.sum(axis=(0,1)),((u[:,take]*x[take])@u[:,take].T.conj()).real,atol=2.e-15)


def test_mask_offsets():
    masks=[np.ones((6,5))]+[np.full((6,5),128) for _ in range(2)]
    masks[0][2,3]=.3
    masks[2][4,2]=129
    for holes in (True,False):
        good=validity(masks,slice(0,5),slice(0,5),holes)
        assert good.sum()==(21 if holes else 23)
        assert not good[1:3,3].any()
        assert good[3:5,2].all()!=holes


def test_common_covariance_ilc():
    rng=np.random.default_rng(20)
    for d in range(2,9):
        C=rng.normal(size=(d,d))
        C=C@C.T+np.eye(d)
        a=rng.uniform(-4.,2.,(d,2))
        a[:,0]=1.
        Z=np.linalg.solve(C,a)
        b,y,t=Z[:,0]/(a[:,0]@Z[:,0]),Z[:,1]/(a[:,1]@Z[:,1]),(Z@np.linalg.inv(a.T@Z))[:,0]
        M=np.stack([b,y,t,a[:,0],a[:,1]])
        V=M@C@M.T
        p,q=b@a[:,1],y@a[:,0]
        f=fit(V)
        np.testing.assert_allclose([f[k] for k in ['p','p_cov','q','q_cov','rho']],[p,p,q,q,0.],atol=1.e-11)
        assert abs(error(V,p,1.-p*q))<1.e-10
        np.testing.assert_allclose(b,p*y+(1.-p*q)*t,atol=1.e-13)
        # For arbitrary input covariance, map closure and this OLS fit persist.
        U=M@M.T
        g=fit(U)
        np.testing.assert_allclose([g['p'],g['q']],[p,q],atol=1.e-11)
        assert abs(g['q_cov']-q)>1.e-5

