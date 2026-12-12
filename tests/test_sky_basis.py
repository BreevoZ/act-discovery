import numpy as np
import pandas as pd
import pytest
from actx.geometry import ARCMIN,vector
from actx.sky_basis import Sources,NCOL,render
from actx.sky_gram import marginal,mask_rows,coords,TILE

HEADER=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=0.,CRVAL2=0.,
            CRPIX1=1.,CRPIX2=7560.5,CDELT1=-1/120,CDELT2=1/120,NAXIS1=43200,NAXIS2=10320)


def mock(dec):
    return pd.DataFrame(dict(ra=[359.97,.02,.05,359.90,160.,.9],
                             dec=dec+np.array([.013,.033,-.04,-.08,.0,.1]),
                             z=[.43,.43,.15,.30,.5,.03],spec=[1,1,0,1,0,1],
                             mass=[.67,.67,.85,1.,.8,5.2],r500=[.43,.43,.45,.45,.51,1.15]))


@pytest.mark.parametrize('dec',[-55.,0.,18.])
def test_spherical_source_pixels(dec):
    w=mock(dec)
    obj=Sources(w,HEADER)
    n,m=45,36
    x,y=-19,round(7559.5+dec*120)-17
    u,v=np.meshgrid(x+np.arange(n),y+np.arange(m))
    a,d=coords(HEADER,u,v)
    ptr,idx=obj.intersect(np.array([0.]),np.array([dec]),.35*np.pi/180)
    assert np.array_equal(idx,[0,1,2,3,5])
    assert np.array_equal(ptr,[0,5])
    weight=np.random.default_rng(736785).uniform(size=(m,n))
    got=render(HEADER,x,y,weight,obj.rows[idx])
    ref=np.zeros((NCOL,n*m))
    for j in range(len(w)):
        row=obj.rows[j]
        dist=np.abs(vector(w.ra[j],w.dec[j],a,d))*ARCMIN
        for k in range(3):
            t=dist*dist*row[7+k]
            ref[int(row[3])+k]+=(weight*row[k+4]*np.exp(-t)*(t<=5.5**2/2)).ravel()
    np.testing.assert_allclose(got,ref,rtol=3.e-10,atol=3.e-12)


def test_marginalization():
    rng=np.random.default_rng(759)
    a=rng.normal(size=(9,100))
    w=rng.uniform(.1,2,size=100)
    centered=(a-(a@w/w.sum())[:,None])*np.sqrt(w)
    x=np.vstack([a,np.ones_like(w)])*np.sqrt(w)
    np.testing.assert_allclose(marginal(x@x.T),centered@centered.T,atol=1.e-11)


def test_half_row_mask():
    m=np.ones((TILE,2))
    m[12,1]=.99
    m[0,0]=0
    a=mask_rows(m,0)
    assert np.array_equal(np.flatnonzero(~a[:,0]),[0,TILE-1])
    assert np.array_equal(np.flatnonzero(~a[:,1]),[11,12,TILE-1])


def test_individual_integrals_match_whole_image():
    from actx.sky_projection import project
    from actx.bridge_native import native
    hdr=dict(HEADER,CRPIX2=101.,NAXIS2=201)
    obj=Sources(mock(0.),hdr)
    pairs=pd.DataFrame(dict(ra=[.01,359.97],dec=[.02,-.03],sep=[21.,10.],phi=[.17,2.24]))
    ft=np.random.default_rng(71531).normal(size=NCOL)
    v=render(hdr,-70,30,np.ones((141,141)),obj.rows)
    im=np.zeros((201,43200),dtype='>f4')
    im[30:171,np.arange(-70,71)]=(ft@v).reshape((141,141))
    ptr,ids,A=project(hdr,pairs,obj,workers=2)
    coeff=ft[obj.rows[ids,3].astype(int)[:,None]+np.arange(3)]
    got=np.add.reduceat(np.einsum('ik,ikq->iq',coeff,A),ptr[:-1],axis=0)
    for j,axis in enumerate([False,True]):
        ref=native(*pairs.values.T,2.,im,hdr,workers=2,axis=axis)
        np.testing.assert_allclose(got[:,3*j:3*j+3],ref[:,:,0],atol=2.e-9)


def test_rotated_images():
    from actx.pair_images import grid,images
    from actx.geometry import sample,destination,car_xy
    hdr=dict(HEADER,CRPIX2=101.,NAXIS2=201)
    pairs=pd.DataFrame(dict(ra=[.01,359.97],dec=[.02,-.03],sep=[21.,8.],phi=[.17,2.24]))
    im=np.random.default_rng(47896).normal(size=(201,43200)).astype('>f4')
    _,nodes=grid()
    out,ref=images(pairs,hdr,im,np.zeros(3,np.int64),np.empty((0,11)),nodes,workers=2)
    assert np.all(out[:,1:]==0.) and np.all(ref[:,:,1:]==0.)
    for b,(a,d,r,phi) in enumerate(pairs.values):
        dest=destination(a,d,r*nodes[:,0],phi+np.arctan2(nodes[:,2],nodes[:,1]))
        expected=sample(im,*car_xy(hdr,*dest))
        np.testing.assert_allclose(out[b,0]/1.e6,expected,atol=3.e-7)
