import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from actx import bearing_masks as m


def test_exact_mask_lookup_against_spherical_cuts():
    rng=np.random.default_rng(9321)
    nx,ny=43200,364
    header=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',NAXIS1=nx,NAXIS2=ny,
         CDELT1=-360./nx,CDELT2=360./nx,CRPIX1=1.,CRPIX2=181.,CRVAL1=0.,CRVAL2=0.)
    src=rng.random((ny,nx),dtype='f4')>.00045
    foot=rng.random((ny,nx),dtype='f4')>.0001
    src[182:188,-1]=False
    foot[145:160,:30]=False
    masks=m.Masks(header,m.em.cap_mask.prefix(foot,.99),m.em.cap_mask.prefix(src,.99))
    ra=rng.uniform(0.,360.,5000)
    ra[:200]=rng.normal(0.,.07,200)%360.
    dec=rng.uniform(-1.5,1.5,len(ra))
    ref=masks.flags(ra,dec,True)
    wide=m.em.masks.flags(masks.foot,header,ra,dec,9.5,9.5,1,np.array([0]),1)[:,0]
    status=m.em.masks.flags(masks.src,header,ra,dec,3.7,9.5,1,np.array([0]),1)[:,0]
    np.testing.assert_array_equal(ref,np.where(wide>0,status,0))
    np.testing.assert_equal(np.unique(ref),[0,1,2])


def test_bearings_against_independent_direct_matches():
    rng=np.random.default_rng(240)
    n=77
    tab=pd.DataFrame(dict(dec=rng.uniform(-18.,-15.,n),ra=rng.uniform(-.5,.5,n)%360.,
        chi=rng.uniform(1300.,1780.,n),z=rng.uniform(.43,.65,n)))
    ref=m.c.points(rng.uniform(-1.,1.,400)%360.,rng.uniform(-19.,-14.,400))
    tree=cKDTree(ref)
    z=rng.uniform(.4,.70,len(ref))
    result=m.hits(tab,tree,z)
    for j,theta in enumerate(m.ANGLES):
        ra,dec=m.rotate(tab,theta)
        np.testing.assert_array_equal(result[j],m.direct(ra,dec,tree,z,tab.z.values))
        r,d=m.em.rotate(tab.ra.values,tab.dec.values,m.SHIFT[2],theta)
        np.testing.assert_allclose(ra[:,2],r,atol=1.e-10)
        np.testing.assert_allclose(dec[:,2],d,atol=1.e-10)


def test_linear_angle_contrasts_and_harmonics():
    from actx import bearing_mask_stats as st
    x=np.deg2rad(m.ANGLES)
    y=1.3+.2*np.cos(2.*x)-.56*np.sin(2.*x)+.08*np.cos(4.*x)
    w=st.weights()
    np.testing.assert_allclose(w['average']@y,1.3)
    np.testing.assert_allclose(w['east_average']@y,.28)
    np.testing.assert_allclose(w['cos2']@y,.2)
    np.testing.assert_allclose(w['sin2']@y,-.56)
    np.testing.assert_allclose(w['even_odd']@y,0.,atol=1.e-12)


def test_deletion_and_influence_shared_orientations():
    from actx import bearing_mask_stats as st
    rng=np.random.default_rng(1991)
    g=19
    p=rng.uniform(.2,.9,size=(g,48,1,1))
    p[0,::2]=0.
    num=rng.normal(size=p.shape+(3,))*p[...,None]
    num[...,0]=num[...,1]+num[...,2]
    _,base,u,loo=st.estimates(dict(power=p,num=num),0,0)
    for h in range(g):
        use=np.arange(g)!=h
        b=st.estimates(dict(power=p[use],num=num[use]),0,0)[1]
        np.testing.assert_allclose(b,loo[h],atol=1.e-10)
        scale=1.+1.e-6*(~use)[:,None,None,None]
        changed=st.estimates(dict(power=p*scale,num=num*scale[...,None]),0,0)[1]
        np.testing.assert_allclose((changed-base)/1.e-6,u[h],atol=1.e-7)
