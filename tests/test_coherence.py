import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord
from actx import coherence as c


def test_association_and_counts():
    rng=np.random.default_rng(492)
    a=pd.DataFrame(dict(ra=[.02,359.99,182.,101.,29.],dec=[15.,15.02,-61.,68.,37.]))
    centers=SkyCoord(a.ra,a.dec,unit='deg')
    pos=centers[np.repeat(np.arange(4),60)].directional_offset_by(
                                2*np.pi*rng.random(240),rng.random(240)**2*.012)
    d=pd.DataFrame(dict(ra=pos.ra.deg,dec=pos.dec.deg,
                       z=rng.uniform(.43,.70,240),w=rng.lognormal(size=240)))
    ref=c.Sample(d)
    result=ref.count(a,1)
    np.testing.assert_array_equal(result,ref.count(a,3))
    z=d.z.values
    for i,p in enumerate(centers):
        theta=p.separation(pos).arcmin
        m=theta<10.
        n=max(m.sum(),1)
        u,v=np.triu_indices(m.sum(),1)
        sep=pos[m][u].separation(pos[m][v]).arcmin
        dv=c.C*np.abs(np.log((1+z[m][u])/(1+z[m][v])))
        vals=[np.histogram(theta,c.EDGES,weights=wt)[0] for wt in [None,d.w.values]]
        vals.append(2*np.histogram(sep,[0,2.5,5,10])[0]/n)
        vals.append(np.histogram(z[m],ref.zb)[0][:-1])
        vals.append([z[m].sum()])
        vals.append([2*((dv>=l)&(dv<h)).sum()/n for l,h in
                     [(0,1500),(0,750),(1500,3000),(6000,7500),(12000,13500)]])
        vals.append([2*((dv<1500)&(sep>=2.5)).sum()/n])
        np.testing.assert_allclose(result[i],np.concatenate(vals),atol=1.e-12)
    with pytest.raises(ValueError):
        ref.count(a,0)
    with pytest.raises(ValueError):
        c.Sample(d.assign(z=.8))


def test_local_intercepts_and_subsets():
    rng=np.random.default_rng(993)
    region=np.repeat([29,31,42],128)
    n=rng.integers(0,21,len(region))
    mask=rng.random(len(region))>.15
    y=rng.normal(size=(len(n),5))
    x=rng.normal(size=(len(n),len(c.NAMES)))
    d=c.moments(region,n,x,y,mask)
    for j,k in enumerate(np.unique(region)):
        pick=mask&(region==k)&(n>=2)
        for term,u in [('scatter',pick),('small',pick&(n<=12))]:
            full=np.c_[x[u],y[u]]
            design=np.eye(n.max()+1)[n[u]]
            residual=full-design@np.linalg.lstsq(design,full,rcond=None)[0]
            np.testing.assert_allclose(d[term][j],residual.T@residual,atol=1.e-12)
