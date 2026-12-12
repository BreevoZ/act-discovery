import numpy as np
import pandas as pd
from actx.neighbor_measure import contrast,anchors,measure,compress,ANGLES,SIGMA
from actx.bridge_pairs import midpoints
from actx.geometry import vector
from actx.sky_basis import Sources


def test_harmonics():
    for k in [1,2,3,4]:
        weights=contrast(k)
        assert weights[0]==1.
        for m in range(k):
            assert abs(weights@np.exp(1j*m*ANGLES))<16*np.finfo(float).eps
        assert (weights@np.cos(k*ANGLES))>.99


def test_equilateral_anchors_and_smoothing():
    # Across the CAR wrap in a southern stripe.
    hdr=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=0.,CRVAL2=0.,
             CRPIX1=1.,CRPIX2=6097.,CDELT1=-1/120,CDELT2=1/120,NAXIS1=43200,NAXIS2=193)
    w=pd.DataFrame(dict(ra=[359.966,.149],dec=[-49.972,-50.04],spec=[1,1],
                        mass=[1.2,.70],r500=[.64,.57],z=[.41,.34]))
    r,d,sep,phi=midpoints(*w[['ra','dec']].values.ravel())
    p=pd.DataFrame(dict(ra=[r],dec=[d],sep=[sep],raa=w.ra.iloc[0],rab=w.ra.iloc[1],
                        deca=w.dec.iloc[0],decb=w.dec.iloc[1],idxa=0,idxb=1))
    X=anchors(p,hdr)[0]
    src=Sources(w,hdr)
    img=np.zeros((193,43200),dtype='>f4')
    u=np.arange(-95,96)
    rr,dd=np.meshgrid(-u/120,np.arange(193)/120-50.8)
    image=np.random.default_rng(632).normal(size=rr.shape)
    img[:,u]=image
    value=measure(p,src,hdr,[img]*3,1,True)
    discrete=compress(p,src,*value)
    convolved=compress(p,src,*measure(p,src,hdr,[img]*3,1))
    assert abs(discrete['comp']).max()<1.e-6
    assert abs(convolved['comp']).max()<1.e-10
    assert (convolved['own']>0).all()
    np.testing.assert_allclose(convolved['X'],discrete['X'],atol=2.e-6)
    for j in range(2):
        a=(-X[j,:,0]/120)%360
        b=X[j,:,1]/120-50.8
        np.testing.assert_allclose(abs(vector(w.ra.iloc[1-j],w.dec.iloc[1-j],a,b)),sep,atol=1.e-10)
        assert abs(vector(w.ra.iloc[j],w.dec.iloc[j],a[0],b[0]))<1.e-10
        signals=[]
        for x,y in zip(a,b):
            d=abs(vector(x,y,rr,dd))
            kernel=np.cos(np.deg2rad(dd))*np.exp(-.5*(d/SIGMA)**2)*(d<=5.5*SIGMA)
            signals.append((img[:,u]*kernel).sum()/kernel.sum())
        for t,order in enumerate([1,3]):
            expect=contrast(order)@signals
            np.testing.assert_allclose(discrete['Y'][0,j,t]/[1.e6,1.e6,1.],expect,atol=1.e-11)
