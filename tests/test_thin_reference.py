"""Brute-force object-specific formulation and exhaustive conditional expectation."""
from itertools import product
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from actx import thin_reference as t


def test_overlap_and_group_mean():
    x=pd.DataFrame(dict(ra=[359.995,.05,359.92,12.,12.06,11.56,212.],
                       dec=[-40.,-40.,-40.1,0.,0.,0.,67.]))
    r=pd.DataFrame(dict(ra=[.01,359.68,12.,12.27,11.8,212.02],
                        dec=[-40.,-40.,0.,0.,0.,67.],w=[.7,2.,1.,4.,1.5,2.]))
    starts=np.array([0,3,6,7])
    signs=np.array(list(product([-1,1],repeat=len(r))),np.int8).T
    counter=t.MarkedReference(r,signs)
    feat,cov,naive=counter.accumulate(x,starts,1)
    for a,b in zip((feat,cov,naive),counter.accumulate(x,starts,3)):
        np.testing.assert_array_equal(a,b)
    u=SkyCoord(x.ra,x.dec,unit='deg')
    v=SkyCoord(r.ra,r.dec,unit='deg')
    radii=u[:,None].separation(v[None,:]).arcmin
    rings=np.searchsorted(t.cg.EDGES,radii,side='right')-1
    d=np.vstack([t.RINGS,np.zeros(4)])[rings]*r.w.values[None,:,None]
    np.testing.assert_allclose(d.sum(axis=1),feat[:,:,0],atol=1.e-13)
    np.testing.assert_allclose(np.einsum('ijk,jd->ikd',d,signs),feat[:,:,1:],atol=1.e-13)
    for g,(l,h) in enumerate(zip(starts[:-1],starts[1:])):
        a=d[l:h]
        e=a-a.mean(axis=0)
        np.testing.assert_allclose(np.einsum('ijk,ijl->kl',e,e),cov[g],atol=1.e-12)
        np.testing.assert_allclose(np.einsum('ijk,ijl->kl',a,a),naive[g],atol=1.e-12)
        f=feat[l:h]
        basis=f-f.mean(axis=0)
        plus=basis[:,:,:1]+basis[:,:,1:]
        minus=basis[:,:,:1]-basis[:,:,1:]
        G=basis[:,:,0].T@basis[:,:,0]
        for alt,sgn in [(plus,1),(minus,-1)]:
            gram=np.einsum('ikd,ild->kl',plus,alt)/signs.shape[1]
            np.testing.assert_allclose(gram,G+sgn*cov[g],atol=1.e-12)
    assert cov[-1].sum()==0. and naive[-1].sum()>0.
