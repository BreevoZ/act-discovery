import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from actx import companion as m, coherence_stats as s


def test_sky_gap():
    d=pd.DataFrame(dict(ra=[359.97,.01,1.46,1.5,10.,10.,11.,16.],
                        dec=[0.,0.,0.,0.,32.,70.,70.,70.]))
    k=np.array([1,0,0,0,0,1,0,0],bool)
    v=SkyCoord(d.ra,d.dec,unit='deg')
    direct=v[:,None].separation(v[None,k]).deg.min(axis=1)>1.50
    np.testing.assert_array_equal(m.d.split(d,k),direct)


def test_gain_and_correlated_delete():
    rng=np.random.default_rng(9771)
    x=rng.normal(size=(36,62,6))
    x[:,:,4]+=x[:,:,1]
    x[:,:,5]+=.5*x[:,:,4]+.7*x[:,:,3]
    y=x-x.mean(axis=1,keepdims=True)
    def part(start):
        a=y[start:start+24]
        return s.View(np.arange(24)+start,np.full(24,62),a.transpose(0,2,1)@a)
    a,b=part(0),part(12)
    e,f=s.estimate(a),s.estimate(b)
    z=m.combine(e,f,m.forecast)
    fixed=m.fixed(e,f)
    rows=y[12:].reshape(-1,6)
    W=rows[:,:4]
    R=rows[:,4]-W@np.linalg.lstsq(W,rows[:,4],rcond=None)[0]
    resid=rows[:,5]-W@rng.normal(size=4)
    np.testing.assert_allclose(z.value[-1],np.mean(resid**2-(resid-e.value[0]*R)**2))
    np.testing.assert_allclose(z.value[-1],fixed.value[0])
    for k in [0,17,35]:
        def contrast(j):
            u,v=[s.estimate(t.weights(1.+j*(t.block==k))) for t in (a,b)]
            return np.array(list(m.forecast(u.value,v.value).values()))
        np.testing.assert_allclose(z.score[k],(contrast(1.e-5)-contrast(-1.e-5))/2.e-5,atol=1.e-8)
        np.testing.assert_allclose(z.deleted[k],contrast(-1.),atol=1.e-12)
