import numpy as np
import pytest
from scipy.special import sph_harm_y
from actx.angular_fields import car_alm,apply
from actx.lensing import loc
from actx.mark_window import modes


def grid(nx=144,ny=39):
    h=dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',CRVAL1=6.,CRVAL2=0.,
           CRPIX1=nx/2.+1,CRPIX2=ny/2.+.5,CDELT1=-360./nx,CDELT2=360./nx,NAXIS1=nx,NAXIS2=ny)
    phi,dec=np.deg2rad(np.meshgrid(6.-(np.arange(nx)-nx/2.)*360/nx,(np.arange(ny)-(ny-1)/2)*360/nx))
    return h,phi,dec


@pytest.mark.parametrize('shift',[0.,.5])
def test_cartesian_moments(shift):
    h,phi,dec=grid()
    mh=dict(h,CRPIX2=h['CRPIX2']+shift)
    field=(np.sin(4*phi)*np.cos(dec)+3*np.sin(2*dec+phi)+3.).astype('>f4')
    mask=np.random.default_rng(78954).random(field.shape).astype('>f4')
    C,mu,area=car_alm(h,field,mask,mh,7,2.,batch=19)
    w=mask.astype(float)
    if shift:
        w[:-1]=(w[:-1]+w[1:])/2.
        w[-1]=0.
    dx=np.deg2rad(h['CDELT2'])
    w*=dx*(np.sin(dec+dx/2)-np.sin(dec-dx/2))
    v=2*field.astype(float)
    np.testing.assert_allclose(area,w.sum(),rtol=1.e-13)
    np.testing.assert_allclose(mu,np.average(v,weights=w),rtol=1.e-13)
    ref=[]
    ell,mult=modes(7)
    for m in range(8):
        for l in range(m,8):
            assert ell[len(ref)]==l and mult[len(ref)]==(1 if m==0 else 2)
            ref.append(np.sum(w*(v-mu)*sph_harm_y(l,m,np.pi/2-dec,phi).conj()))
    np.testing.assert_allclose(C,ref,atol=1.e-13)
    k=np.ones_like(field)
    np.testing.assert_allclose(car_alm(h,k,mask,mh,9)[0],0.,atol=1.e-13)


def test_fullsky_dipole_and_repack(monkeypatch):
    h,phi,dec=grid(720,360)
    field=.3*np.sin(dec)+np.cos(dec)*np.cos(phi+.1)
    a,mu,area=car_alm(h,field,np.ones_like(field),h,7)
    assert abs(mu)<1.e-14
    np.testing.assert_allclose(area,4*np.pi,rtol=1.e-12)
    monkeypatch.setattr('actx.angular_fields.taper',lambda x: np.array([0.,1.,0.]))
    z=loc(np.array([0.,120.,311.]),np.array([0.,40.,-74.]))
    theory=.3*np.cos(z[:,0])+np.sin(z[:,0])*np.cos(z[:,1]+.1)
    np.testing.assert_allclose(apply(modes(7)[0],a,'dipole',z),theory,atol=5.e-6)


def test_joint_projection_matches_pairs():
    import pandas as pd
    from actx.angular_analysis import regress,cut,compare,gradients
    rng=np.random.default_rng(541195)
    n=1800
    z=rng.uniform(.71,1.09,n)
    loc=rng.integers(0,36,n)
    x=rng.normal(size=n)
    y=x-.5*rng.normal(size=n)
    a=pd.DataFrame(dict(ra=loc*6.1+.5,dec=-6-loc/3.,logM=x,logN=y,source=1,z=z))
    f=pd.DataFrame(rng.normal(size=(n,6)),columns=list('abcdef'))
    f['a']+=x+2*y
    f['c']+=y-x
    f['f']+=x+2*y
    joint=regress(a,f)
    for i,j in [(0,2),(5,0)]:
        single=regress(a,f.iloc[:,[i,j]])
        B,C=cut(joint,[i,j])
        np.testing.assert_allclose(B,single['B'],atol=1.e-10)
        np.testing.assert_allclose(C,single['cov'],atol=1.e-10)
    v=compare(joint,f,[('a','c'),('a','f')],'test')
    assert v.common_q.iat[0]>50 and v.common_q.iat[1]<10.
    p=gradients(joint,f,'test')
    np.testing.assert_allclose(p.logM.values,B0:=joint['B'][:,0])
    assert abs(B0[0]-1.)<.2


def test_rotation_against_synthesis(monkeypatch):
    from actx.angular_window import rotation
    from actx.mark_window import window
    from actx.lensing import synth
    L=36
    rng=np.random.default_rng(786566)
    ra,dec=rng.uniform(-360.,360.,78),rng.uniform(-90.,90.,78)
    w=rng.normal(size=78)
    b=window(w,loc(ra,dec),L,epsilon=1.e-12)
    alm=rng.normal(size=len(b))+1j*rng.normal(size=len(b))
    alm[:L+1]=alm[:L+1].real
    ell,m=modes(L)
    f=rng.random(size=L+1)
    monkeypatch.setattr('actx.angular_window.taper',lambda k:f)
    shifts=np.array([0.,-32.,2.5,130.,270.,360.,800.])
    curve=rotation(alm,b,L,['test'],shifts)['test']
    expected=[w@synth(alm*f[ell],loc(ra+s,dec),L,epsilon=1.e-12) for s in shifts]
    np.testing.assert_allclose(curve,expected,rtol=1.e-11,atol=1.e-10)
