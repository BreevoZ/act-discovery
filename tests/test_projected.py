import numpy as np
import pandas as pd
from actx.projected import stats,scaled,edges
from actx.pivotal import analyze


def test_log_contrast_and_reference():
    rng=np.random.default_rng(37)
    n=24
    a=pd.DataFrame(dict(ra=np.arange(n)*9.,dec=1.))
    data=rng.uniform(2.,5.,(n,12))
    x=data.mean(axis=0)
    v=analyze(a,data,np.ones(n,bool))
    r=stats(v)
    def amp(m):
        return m[0]*m[3]/(m[1]*m[2])
    np.testing.assert_allclose(r['amplification_relative'],amp(x)/amp(x[4:]))
    np.testing.assert_allclose(r['joint'],(x[0]-x[1]-x[2]+x[3])/(x[8]-x[10]))
    u=np.log([amp(row)/amp(row[4:]) for row in n*x-data])
    np.testing.assert_allclose(r['amplification_relative_log_jack'],u.std()*np.sqrt(n-1))
    # Multiplicative tilts on both spectra may bias one ratio, but cancel here.
    data[:,[0,4]]*=.75
    v2=analyze(a,data,np.ones(n,bool))
    np.testing.assert_allclose(stats(v2)['amplification_relative'],r['amplification_relative'])


def test_scaled_pairs():
    p=dict(n=2,i=np.array([0,0,0,1,1]),x=np.array([.9,1.1,1.1,1.,1.1]),
           z=np.array([.67,.72,.68,.60,.7]),w=np.full(5,2.),g=np.array([1,0,1,0,0]),
           high=np.array([1,1,0,1,1]),unweighted_sys=np.ones(5),totals=np.array([[1.]*5,[2.]*5]))
    np.testing.assert_allclose(scaled(p,'deep'),[1.,2.,0.,2.,2.])
    d=edges(p,np.array([.7,.6]))
    np.testing.assert_allclose(d['separated'],[[0.,10.,5.,5.],[0.,0.,0.,0.]])
    np.testing.assert_allclose(d['tight'],[[0.,0.,0.,0.],[40.,0.,0.,0.]])
