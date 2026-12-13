"""Independent tests of external-sky matching and the within-stratum statistic."""
import numpy as np
import pandas as pd
from actx import local_response as lr, dipole_marks as dm, selection_planck as p


def test_strata_implementations():
    rng=np.random.default_rng(404)
    a=pd.DataFrame(dict(tracer=rng.integers(0,2,3000),ntile=rng.integers(1,4,3000),
                    block=rng.integers(15000,15004,3000),north=rng.random(3000)>.3,
                    C=rng.integers(1,4,3000),fraction=rng.integers(6,9,3000)*.1,
                    z=rng.uniform(.8,1.25,3000),weight=rng.lognormal(size=3000)))
    y=rng.normal(size=len(a))
    data=pd.concat(lr.contrasts(a,dict(field=y),minimum=1))
    for (b,t),ix in a.groupby(['block','tracer']).indices.items():
        s=data[(data.block==b)&(data.survey==lr.r.TAGS[t])].set_index('scheme')
        for key in dm.CONDITIONS:
            w,n,k=dm.multiplier(a.iloc[ix],key)
            assert n==s.loc[key,'strata'] and k==s.loc[key,'variable']
            np.testing.assert_allclose(s.loc[key,'field'],np.average(y[ix],weights=w)-y[ix].mean(),atol=1.e-14)
        v,size,_,_=lr.strata(a.iloc[ix])
        take=size>=5
        if take.any():
            assert s.loc['five','n']==take.sum()
            np.testing.assert_allclose(s.loc['five','field'],((v-1)*y[ix])[take].mean(),atol=1.e-14)


def test_high_latitude_displacements():
    d=pd.DataFrame(dict(ra=[.001,359.99,125,29],dec=[26.,74.9,-70.,-30.]))
    def vectors(shift):
        theta,phi=p.coords(d,shift).T
        return np.stack([np.sin(theta)*np.cos(phi),np.sin(theta)*np.sin(phi),
                        np.cos(theta)],axis=1).reshape(len(d),-1,3)
    for shift in p.SHIFTS:
        z=vectors(shift)
        dist=2*np.arcsin(.5*np.linalg.norm(z-z[:,:1],axis=-1))*180*60/np.pi
        target=np.broadcast_to(abs(p.r.g.OFFSET),dist.shape)
        np.testing.assert_allclose(dist,target,rtol=.0002,atol=1e-9)
        np.testing.assert_allclose(dist[:,1::2],dist[:,2::2],atol=1e-8)
