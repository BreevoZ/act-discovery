import numpy as np
import pandas as pd
from actx import racs_survivor_pivot as p


def test_fixed_flux_transformation_and_influence():
    rng=np.random.default_rng(951)
    n=800
    a=rng.normal(-.8,.3,n)
    f=rng.uniform(25.,230.,n)
    g=f*np.exp(p.FREQ*a)
    w=pd.DataFrame(dict(ra=np.arange(n)%18+3.,dec=-27.,code=np.arange(n)%2,F=f,
           n_flux=g,s_flux=f,D=rng.normal(size=n)))
    y=np.tile((-.4*a+2.*np.log(f/80.))[:,None],(1,14))
    y[:,-1]=0.
    design,scale=p.designs(w,'north','no_shape')
    results=p.evaluate(design,scale,w,y,np.arange(n)%8,'north')
    np.testing.assert_allclose(results['linear_low'][:,1],-.4,atol=1.e-10)
    np.testing.assert_allclose(results['linear_high'][:,1],-.4-2.*p.FREQ,atol=1.e-10)
    for key in ['linear_low','low','high','middle']:
        val,profile=p.influence(w,*design[key],y)
        np.testing.assert_allclose(val,results[key][0],atol=1.e-10)
        assert profile['top10']<1. and profile['effective']<n


def test_axis_changes_and_independent_spectra():
    w=pd.DataFrame(dict(F=[30.,90.],flux=[33.,82.],p_flux=[28.,99.],
                        n_flux=[18.,45.],s_flux=[36.,61.]))
    for case in ['first','second','main']:
        x,y,a,d=p.spectrum(w,'north',case)
        np.testing.assert_allclose(x*np.exp(a*d),y)
        _,_,b,q=p.spectrum(w,'legacy',case)
        np.testing.assert_allclose(b,np.log(w.n_flux/w.s_flux)/p.OLD)


def test_keep_common_objects():
    w=pd.DataFrame(dict(F=[20.,50.,60.,70.],n_flux=[19.,42.,55.,299.],n10=True,
                        s10=[True,True,True,False],dec=[-38.,-35.,-31.,-27.],s_flux=[23.,21.,19.,10.]))
    np.testing.assert_equal(p.keep_rows(w,'legacy','common'),[False,True,False,False])
    np.testing.assert_equal(p.keep_rows(w,'extension','main'),[False,False,False,True])
