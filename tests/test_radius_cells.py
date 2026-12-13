import numpy as np
import pytest
from actx import radius_cells as c
from actx.geometry import car_xy
from scipy.spatial import cKDTree


def image(fill=False):
    rng=np.random.default_rng(5532)
    a=rng.integers(0,3,(283,275),dtype=np.uint8)
    b=rng.normal(size=a.shape+(5,))
    if fill:
        a[:]=1
        b[:]=[3.,.5,.3,66.,-2.]
    b[a==0]=np.nan
    return c.Patch(np.array([[130.91,143.14],[135.2,148.4],[132.34,134.16],
                     [134.5,137.75],[121.11,143.11]]),
                   np.array([1088.,1489.,2121.,1764.,3095.]),-.32,a,b)


@pytest.mark.parametrize('sub',[1,2,3])
def test_surface(sub):
    p=image()
    data=p.measure(sub)
    np.testing.assert_allclose(data,np.stack([p.brute(i,sub) for i in range(len(p.chi))]),
                               rtol=2.e-10,atol=5.e-16)
    k=[0,4]
    np.testing.assert_array_equal(p.measure(sub,k),data[k])
    r=c.rings(data)
    m,v,y,g,f=c.profiles(r)
    assert (g>=0.).all() and (g<=1.).all()
    assert (f>=0.).all() and (f<=1.).all()
    p.values[p.flag==0]=1.e13
    np.testing.assert_array_equal(data,p.measure(sub))
    p.values+=21.
    m1,v1,y1,g1,f1=c.profiles(c.rings(p.measure(sub)))
    np.testing.assert_allclose(m1,m+21.,atol=2.e-12)
    np.testing.assert_allclose(v1,v,atol=2.e-12)
    np.testing.assert_allclose(y1,y,atol=2.e-12)


def test_uniform():
    p=image(True)
    g=4.*np.pi*c.boundaries(p.chi)
    for sub,tolerance in [(1,.06),(8,.005)]:
        raw=p.measure(sub)
        np.testing.assert_allclose(raw[:,:,0],g,rtol=tolerance)
        m,v,y,w,f=c.profiles(c.rings(raw))
        np.testing.assert_allclose(m,np.broadcast_to(p.values[0,0],m.shape),atol=1.e-10)
        for z in [v,y,w-1,f]:
            np.testing.assert_allclose(z,0.,atol=1.e-10)
        p.flag[:]=2
        mm,vv,yy,ww,ff=c.profiles(c.rings(p.measure(sub)))
        np.testing.assert_allclose(ff,1.)
        np.testing.assert_allclose(yy,0.)
        np.testing.assert_allclose(vv,0.,atol=2.e-11)
        p.flag[:]=1
    p.flag[:]=0
    with pytest.raises(ValueError):
        c.profiles(c.rings(p.measure()))


def test_bad():
    p=image()
    p.pos[0]=1
    with pytest.raises(ArithmeticError):
        p.measure()
    p=image()
    p.values[p.flag==1]=np.nan
    with pytest.raises(ArithmeticError):
        p.measure()
    p=image()
    p.flag[0]=3
    with pytest.raises(ArithmeticError):
        p.measure()
    with pytest.raises(ValueError):
        p.measure(0)
    with pytest.raises(ValueError):
        c.boundaries(np.array([1.e5]))


def test_wrap():
    im=np.arange(50).reshape(5,10)
    for a in [-3,0,5,6,17]:
        np.testing.assert_array_equal(c.cut(im,1,4,a,a+6),im[1:4,np.arange(a,a+6)%10])
    with pytest.raises(ValueError):
        c.cut(im,-1,2,0,5)


def header():
    return dict(CTYPE1='RA---CAR',CTYPE2='DEC--CAR',NAXIS1=43200,NAXIS2=320,
        CRVAL1=0.,CRVAL2=0.,CRPIX1=21601.,CRPIX2=160.5,CDELT1=-1./120.,CDELT2=1./120.)


def unit(ra,dec):
    r,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)+np.zeros_like(r)],axis=-1)


def test_disks():
    h=header()
    cat=unit([179.97,180.03,179.9,12.,185.],[-.056,.06,.032,.1,.1])
    xy=c.cluster_xy(h,cat)
    disk=c.disks(h,xy,128,180,-33,27)
    rr=180.-np.arange(-33,27)[None,:]/120.
    dd=(np.arange(128,180)[:,None]-159.5)/120.
    test=cKDTree(cat).query(unit(rr,dd))[0]
    np.testing.assert_array_equal(disk,test<=2.*np.sin(2.5*c.ARCMIN))


def test_belt():
    h=header()
    ra=np.array([179.99,180.04,179.88])
    dec=np.array([-.09,.025,.05])
    chi=np.array([2480.,1731.,2088.])
    ny,nx=h['NAXIS2'],h['NAXIS1']
    # Zero-stride fake full longitude maps with a mask transition.
    lat=np.arange(ny+1)
    mask=np.where(lat==153,0,128)
    cols=lambda v:np.broadcast_to(v[:,None],(len(v),nx))
    maps=[cols(np.cos(lat[:-1]/51.+k)/c.UNIT[k]) for k in range(5)]
    inputs=h,maps,c.UNIT,[cols(mask/128.),cols(mask),cols(mask)]
    xy=car_xy(h,ra,dec)
    p=c.prepare(inputs,ra,dec,chi,xy)
    y0,x0=p.origin
    assert x0%nx+p.flag.shape[1]>nx
    np.testing.assert_array_equal(np.where(p.flag[:,0]==0)[0]+y0,[152,153])
    np.testing.assert_allclose(p.measure(),np.stack([p.brute(k) for k in range(3)]),atol=2.e-16)
    with pytest.raises(ValueError):
        c.prepare(inputs,ra,dec+1.,chi,xy)
