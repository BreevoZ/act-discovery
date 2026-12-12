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



def test_products():
    from actx.ilc_adjoint import products,GRID
    rng=np.random.default_rng(642)
    for n in (64,65):
        a=rng.standard_normal((3,4,n,n))
        b=rng.standard_normal((5,n,n))
        c=products(a,b,13.)
        np.testing.assert_allclose(c.sum(axis=-1),np.einsum('ijkl,mkl->ijm',a,b),atol=3.e-12)
    # Exact response for one oriented plane wave.
    v=np.broadcast_to(np.sin(2.*np.pi*7*np.arange(96)/96),(1,96,96))
    m=products(v,v,0.)[0,0]
    np.testing.assert_allclose(m@GRID/m.sum(),7*43200/96,atol=1.e-10)


def test_scatter():
    from actx.ilc_adjoint import scatter
    from actx.velocity_aperture import integrate
    rng=np.random.default_rng(153)
    ny,nx=96,43200
    for dec0 in (0.,17.):
        hdr=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL2=0.,CRVAL1=0.,NAXIS1=nx,
                 NAXIS2=ny,CDELT1=-1./120.,CDELT2=1./120.,CRPIX1=1.,CRPIX2=1.-120.*dec0)
        v=np.zeros((ny,nx),dtype='>f4')
        v[:,:ny]=rng.standard_normal((ny,ny))
        xy=rng.uniform(26.,70.,(23,2))
        ra,dec=-xy[:,0]/120.,dec0+xy[:,1]/120.
        w=rng.standard_normal((len(xy),3))
        q,e=integrate(hdr,[v],ra,dec)
        a=scatter(np.c_[xy,np.deg2rad(dec)],w,ny)
        np.testing.assert_allclose(a.sum(axis=(2,3)),0.,atol=4.e-14)
        np.testing.assert_allclose(w.T@q[:,:,0],(a*v[:,:ny]).sum(axis=(-2,-1)),atol=2.e-12)



def test_transfer_influence():
    from actx.ilc_stack import interpolate,influence,fields,RESIDUALS,BANDS,GRID
    rng=np.random.default_rng(901)
    n=np.array([201.,300.,400.,113.])
    w=rng.uniform(size=(len(n),9))
    w[w<.2]=0.
    w/=w.sum(axis=1,keepdims=True)
    t=rng.normal(size=(9,len(BANDS),5,26))
    t[:,:,0]=t[:,:,2]*.3-t[:,:,1]*2.7+.08*t[:,:,0]
    v=t@t.swapaxes(-2,-1)
    m=np.tensordot(w,v,axes=1)
    s=rng.normal(size=(len(n),5,len(GRID)))
    dh=rng.normal(size=9)
    a=influence(dict(w=w,v=v,m=m),interpolate(m),s,n)
    def level(factor):
        u=w*np.exp(factor*dh)
        u/=u.sum(axis=1,keepdims=True)
        f=interpolate(np.tensordot(u,v,axes=1))
        ans=fields(s[:,None,None],f)
        return np.array([ans[k].sum() for k in RESIDUALS])/n.sum()
    h=1.e-4
    np.testing.assert_allclose(dh@a,(level(h)-level(-h))/(2*h),rtol=1.e-7,atol=1.e-11)

