import pytest
import numpy as np
import pandas as pd
from actx import pair_grid as k


def test_moments():
    x,w=np.polynomial.legendre.leggauss(5)
    u=(x+1.)*.5
    v=k.weights(u)[:,0]
    np.testing.assert_allclose(.5*w@np.stack([v,u*v,v**2],axis=1),[0.,0.,1.],atol=1.e-14)


@pytest.mark.parametrize('scale,step',[(1,24.),(2,32.),(3,12.)])
def test_grid(scale,step):
    rng=np.random.default_rng(624015)
    ref=[]
    pos=[(0.,0.,1000.),(-.01,-4.,1001.),(359.9001,52.,1011.),(178.,89.96,1002.),
         (1.,-89.99,997.),(241.,90.,1023.),(123.,-90.,998.),(359.,28.,1102.)]
    for lon,lat,r in pos:
        n=1300
        dx=rng.normal(size=n) if abs(lat)<88. else rng.uniform(-180.,180.,size=n)
        ref.append(pd.DataFrame(dict(ra=lon+dx,
              dec=np.clip(lat+rng.normal(size=n),-90.,90.),
              chi=r+rng.uniform(-118.,118.,size=n),q=rng.uniform(.1,2.,size=n),
              list_id=rng.integers(0,3,size=n))))
    grid=k.Grid(ref,scale=scale,step=step)
    check=np.stack([grid.brute(*p) for p in pos])
    v=grid.measure(*np.array(pos).T)
    np.testing.assert_allclose(v,check,rtol=5.e-11,atol=3.e-10)
    np.testing.assert_array_equal(v,grid.measure(*np.array(pos).T,threads=3))
    assert (v[:,:,:,1,:]>0.).sum()>len(pos)*10


def test_shell_boundaries_and_self():
    d=np.array([0.,11.,12.,23.,24.,46.,48.,71.,72.,83.,84.,107.,108.,109.,-24.,-72.,-84.,-108.])
    src=pd.DataFrame(dict(ra=np.full(len(d),.2),dec=0.,chi=1000.+d,q=1.,list_id=1))
    extra=pd.DataFrame(dict(ra=[0.,.0499,.0501],dec=0.,chi=1000.,q=[3.,5.,7.],list_id=2))
    g=k.Grid([src,extra])
    y=g.measure([0.],[0.],[1000.])[0]
    factor=12./np.sqrt(k.RADII**2-(2000.*np.sin(1.5*k.ARCMIN))**2)
    np.testing.assert_allclose(y[1,:,1,:],np.array([2.,2.,3.,2.,3.])[:,None]*factor)
    np.testing.assert_allclose(y[2,0,1,:],7.*factor)
    assert not y[0].any()
    np.testing.assert_allclose(y,g.brute(0.,0.,1000.),atol=1.e-10)


def test_radius_membership():
    r=1800.
    sep=np.array([.1,7.99999,8.00001,11.99999,12.00001,15.99999,16.00001])
    src=pd.DataFrame(dict(ra=np.rad2deg(2.*np.arcsin(.5*sep/r)),dec=0.,chi=r,q=1.,list_id=0))
    g=k.Grid([src])
    y=g.measure([0.],[0.],[r])[0]
    factor=12./np.sqrt(k.RADII**2-(2.*r*np.sin(1.5*k.ARCMIN))**2)
    np.testing.assert_allclose(y[0,0,1,:]/factor,[1.,3.,5.])
    np.testing.assert_allclose(y,g.brute(0.,0.,r),atol=1.e-9)


def test_grid_errors():
    a=pd.DataFrame(dict(ra=[0.,1.],dec=0.,chi=1000.,q=1.,list_id=1))
    with pytest.raises(ValueError):
        k.Grid([a.assign(q=-1.)])
    with pytest.raises(ValueError):
        k.Grid([a.assign(list_id=3)])
    g=k.Grid([a])
    with pytest.raises(ValueError):
        g.measure([0.],[91.],[1100.])
    with pytest.raises(ValueError):
        g.measure([0.],[0.],[1100.],threads=9)
