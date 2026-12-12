import numpy as np
import pandas as pd
from actx.mark_stats import design,moments,refit,fieller
from actx.mark_model import response
from actx.mark_pressure import aperture
from actx.sky_basis import Sources,render


def test_partial_slope_dense_and_cases():
    rng=np.random.default_rng(7994)
    n=800
    g=np.repeat(np.arange(8),100)
    X=np.column_stack([np.ones(n),rng.normal(size=(n,2))])
    X[g==0,2]=.02
    Z=rng.normal(size=n)+X[:,1]
    Y=np.einsum('ij,ijk->ik',X,rng.normal(size=(8,3,3))[g])+Z[:,None]*[.5,1.,-1.]+rng.normal(size=(n,3))*.02
    blocks=rng.integers(7,size=n)
    p=moments(g,X,Z,Y,blocks)
    full=np.column_stack([Z]+[X*(g[:,None]==k) for k in range(8)])
    fit=np.linalg.lstsq(full,Y,rcond=None)[0]
    np.testing.assert_allclose(p['slope'],fit[0],atol=1.e-10)
    jack=refit(g,X,Z,Y,blocks)
    for j,v in enumerate(jack):
        keep=blocks!=j
        np.testing.assert_allclose(v,np.linalg.lstsq(full[keep],Y[keep],rcond=None)[0][0],atol=1.e-10)
    # Clustered covariance against the full OLS influence matrix.
    h=np.linalg.pinv(full)[0,:,None]*(Y-full@fit)
    scores=np.array([h[blocks==j].sum(axis=0) for j in range(7)])
    np.testing.assert_allclose(p['cov'][:3,:3],scores.T@scores*(7./6.),atol=1.e-13)


def test_tied_ranks():
    d=pd.DataFrame(dict(spec=1,source=1,z=[.15,.15,.15,.15,.2,.15],logM=[0.,0.,0.,0.,0.,.05],S=[2.,2.,1.,3.,9.,9.]))
    k,g,X,Z,pct=design(d,np.ones(6,bool),min_n=4)
    np.testing.assert_equal(k,np.arange(4))
    np.testing.assert_allclose(pct,[.5,.5,.125,.875])
    assert Z.sum()==0.


def test_weak_normalization():
    lo,hi=fieller(.1,.3,np.eye(2),1.96)
    assert np.isnan(lo) and np.isnan(hi)
    lo,hi=fieller(.2,1.,np.diag([.01,0.]),2.)
    np.testing.assert_allclose([lo,hi],[0.,.4])


def test_analytic_mark_prediction():
    h=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=0.,CRVAL2=0.,
           CRPIX1=1.,CRPIX2=101.,CDELT1=-1/120,CDELT2=1/120,NAXIS1=43200,NAXIS2=201)
    w=pd.DataFrame(dict(ra=[.0125],dec=[-.026],z=[.40],mass=[1.32],spec=[1],r500=[.61]))
    src=Sources(w,h)
    x=render(h,-90,10,np.ones((181,181)),src.rows)
    ix=int(src.rows[0,3])
    model=np.zeros((201,43200),dtype='>f4')
    model[10:191,np.arange(-90,91)]=x[ix:ix+3].sum(axis=0).reshape(181,181)
    from actx.geometry import ARCMIN,vector
    ra=np.array([.0125,.04,.09,359.86])
    dec=np.array([-.026,.012,-.02,.05])
    data=aperture(ra,dec,h,[model]*3,1)
    d2=abs(vector(ra,dec,w.ra[0],w.dec[0])*ARCMIN)**2
    for j,s in enumerate([.75,1.5,3.]):
        m=response(d2,src.rows,s)
        np.testing.assert_allclose(data[:,j,0],m.sum(axis=1),atol=3.e-6)
