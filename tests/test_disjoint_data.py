import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
from actx import disjoint_data as d


def sky(seed):
    rng=np.random.default_rng(seed)
    x=SkyCoord(np.arange(16)*22.+.02,rng.uniform(-30.,10.,16),unit='deg')
    p=x[np.repeat(np.arange(16),18)].directional_offset_by(
        rng.uniform(0.,2.*np.pi,16*18),rng.uniform(.0001,.0012,16*18))
    ra,dec=p.ra.deg,p.dec.deg
    n=len(ra)
    z=np.expm1((125000.+rng.normal(size=n)*2500.)/d.q.C)
    frame=pd.DataFrame(dict(id=np.arange(n),ra=ra,dec=dec,z=z,
              block=d.measure.sky_blocks(ra,dec),strict=rng.random(n)<.8))
    catalog=cKDTree(d.q.points(x[::2].ra.deg,x[::2].dec.deg))
    return d.Sample.make(frame,rng.normal(size=(n,4)),(.4,.7)),catalog


def test_all_sums_against_individual_terms():
    a,cat=sky(83616)
    for band in d.g.WINDOWS:
        t=d.accumulate(a,cat,band,batch=11,workers=1)
        d.check(t,band)
        b=d.accumulate(a,cat,band,batch=300,workers=4)
        d.check(b,band)
        for k in t:
            np.testing.assert_allclose(t[k],b[k],atol=1.e-10)
        full=np.zeros_like(t['total'])
        e=d.g.graph(a.xyz,a.velocity,d.g.WINDOWS[band])
        for term in d.g.stream(a.xyz,e):
            area,output,weights=d.columns(a,term,cat,band)
            np.testing.assert_allclose(output[:,1],np.mean(a.y[term.row,2],axis=1))
            for i,g in enumerate(area):
                key=np.searchsorted(t['block'],g)
                outer=np.outer(term.w[i],output[i])
                full[key]+=np.array([f[i] for f in weights.values()])[:,None,None]*outer
        np.testing.assert_allclose(full,b['total'],atol=1.e-10)
