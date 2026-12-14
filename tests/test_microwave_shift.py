import numpy as np
from astropy.coordinates import angular_separation,position_angle
from actx import microwave_shift as a


def native():
    return np.array([0,43199,21473,30000,200,201]),np.array([17,10232,7560,5400,2123,2125])


def test_coverage_with_native_pixel_seam():
    u,v=native()
    p=a.box(u,v)
    for i in range(len(u)):
        r,d=a.m.x.coordinates(v[i]+.5,u[i]+.5)
        dy,dx=np.mgrid[-10:11,-22:23]
        x=(u[i]+dx)%a.m.NX
        y=v[i]+dy
        ra,dec=a.m.x.coordinates(y+.5,x)
        use=abs(a.q.p.geo.vector(r,d,ra,dec))<=3.
        j=p['j']==i
        np.testing.assert_array_equal(p['u'][j],x[use])
        np.testing.assert_array_equal(p['v'][j],y[use])


def test_geodesic_derivative():
    u,v=native()
    p=a.box(u,v)
    j=p['j']
    delta=11.5
    xx,yy=a.offsets(u)*delta,a.offsets(v)*delta
    r,d=a.m.x.coordinates(v+.5+yy/30.,u+.5+xx/30.)
    ra,dec=a.m.x.coordinates(p['v']+.5,p['u'])
    pos=np.deg2rad(r[j]),np.deg2rad(d[j]),np.deg2rad(ra),np.deg2rad(dec)
    sep=angular_separation(*pos)
    pa=position_angle(*pos).rad
    chord,x,y=a.location(p,xx,yy)
    np.testing.assert_allclose(chord,4.*np.sin(sep/2.)**2,atol=1.e-16)
    np.testing.assert_allclose(x,-np.sin(sep)*np.sin(pa),atol=1.e-14)
    np.testing.assert_allclose(y,np.sin(sep)*np.cos(pa),atol=1.e-14)
    z=np.random.default_rng(125).normal(size=len(j))
    for radius in a.RADII:
        w=a.kernel(j,p['area'],radius,(chord,x,y))
        for k in range(3):
            np.testing.assert_allclose(np.bincount(j,weights=w[k]),float(k==0),atol=2.e-14)
        def independent(distance,angle):
            u,d1=a.q.p.geo.destination(r,d,distance,angle)
            t=angular_separation(np.deg2rad(u[j]),np.deg2rad(d1[j]),*pos[2:])
            geo=np.maximum(1.-(np.sin(.5*t)/np.sin(.5*radius*a.m.ARCMIN))**2,0.)**4
            weighted=geo*np.cos(pos[3])
            return np.bincount(j,weights=weighted*z)/np.bincount(j,weights=weighted)
        for k,phi in enumerate([0.,.5*np.pi]):
            step=.0001
            gradient=(independent(step,phi)-independent(-step,phi))/(2.*step)
            np.testing.assert_allclose(np.bincount(j,weights=w[k+1]*z),gradient,atol=1.e-7,rtol=1.e-7)


def test_signs():
    u,v=native()
    assert np.array_equal(a.offsets(np.arange(6)),[1.,0.,-1.,1.,0.,-1.])
    p=a.box(u,v)
    z=a.measure(p,a.offsets(u),a.offsets(v),[p['dl']/a.m.ARCMIN,p['lat']/a.m.ARCMIN])
    assert np.min(z[:,:,:,0,1])>.9
    assert np.min(z[:,:,:,1,2])>.9
    assert np.max(np.abs(z[:,:,:,0,2]))<.02
