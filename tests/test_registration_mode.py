import numpy as np
import pandas as pd
from actx import registration_mode as m


def test_chord_score_and_angular_derivatives():
    rng=np.random.default_rng(31226)
    a=rng.uniform(0.,360.,20)
    d=rng.uniform(-60.,21.,len(a))
    slot=np.arange(20)%9
    shift=np.array([18.,10.])
    ra,dec=m.r.p.positions(a-shift[0]/3600.,d+shift[1]/3600.)
    k=(np.arange(len(a)),slot)
    t=rng.uniform(2.,30.,len(a))
    u,v=m.r.g.destination(ra[k],dec[k],t/60.,rng.uniform(-3.,3.,len(a)))
    def f(x):
        return m.kernel(a,d,slot,u,v,x)
    q=f(shift)
    chord=2.*np.sin(t*m.SEC/2.)/m.SEC
    np.testing.assert_allclose(q[:,0],np.exp(-.5*(chord/14.)**2),rtol=0.,atol=1.e-9)
    for j,step in enumerate(.001*np.eye(2)):
        numeric=(f(shift+step)-f(shift-step))/.002
        np.testing.assert_allclose(numeric[:,0],q[:,1+j],atol=1.e-8)
        np.testing.assert_allclose(numeric[:,1:3],m.hess(q)[:,:,j],atol=1.e-8)


def test_known_recovered_mode():
    rng=np.random.default_rng(62)
    n=360
    t=pd.DataFrame(dict(ra=rng.uniform(0.,360.,n),dec=rng.uniform(-60.,22.,n)))
    z=dict(center=np.arange(n),slot=np.zeros(n,int),
           ra=t.ra.values-(16.+rng.normal(size=n))/3600.,
           dec=t.dec.values+(14.+rng.normal(size=n))/3600.)
    q=m.fit(t,z,np.ones(n,bool),np.arange(n)%19)
    assert abs(q['ra_west']-16.)<.2 and abs(q['dec_north']-14.)<.2
    assert 0.<q['se_n']<.2
