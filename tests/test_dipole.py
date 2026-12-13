"""Geometry and normalization of paired measurements at strict Z3b centers."""
import numpy as np
import pandas as pd
from actx import dipole_regions as r, dipole_diagnostics as d


def test_spectral_rotation():
    rng=np.random.default_rng(982)
    v=rng.standard_normal((40,11,len(r.g.LABELS),2)).view('c16')[...,0]
    v[:,2]=0.
    valid=rng.random((40,11))>.2
    valid[:,0]=True
    w=r.weights(valid)
    x=d.fields(v,w)
    y=d.fields(v*1j,w)
    for key in x:
        sign=-1 if key in d.TENSOR[:2] else 1
        equiv={'west':'north','north':'west'}.get(key,key)
        np.testing.assert_allclose(x[key],sign*y[equiv],atol=1e-14)
    h=x['dG_T']+x['dG_dH']
    np.testing.assert_allclose(h,x['dG_B'],atol=1.e-14)
    with np.errstate(all='raise'):
        np.testing.assert_allclose(d.radial(np.array([0j,3+4j,1j]),2.),[0.,1.2+1.6j,1j])


def test_paired_masks():
    rng=np.random.default_rng(237)
    valid=rng.random((151,11))>.4
    tab=pd.DataFrame({'code':(valid*(1<<np.arange(11))).sum(axis=1)})
    np.testing.assert_array_equal(valid,r.eligible(tab))
    val=rng.normal(size=valid.shape)
    paired=r.pair(r.weights(valid),val)
    slow=[v[0]-np.mean(v[1:][mask[1:]]) if mask[0] and sum(mask[1:])>=4 else 0.
          for v,mask in zip(val,valid)]
    np.testing.assert_allclose(paired,slow,atol=1.e-15)


def test_regional_ratios():
    rng=np.random.default_rng(412)
    tbl=rng.normal(size=(14,5))
    n=rng.integers(1,5000,size=len(tbl))
    val,H,delete=r.location(tbl,n)
    np.testing.assert_allclose(val,np.average(tbl,weights=n,axis=0))
    np.testing.assert_allclose(H.sum(axis=0),0.,atol=1e-15)
    for i in range(len(n)):
        ix=np.arange(len(n))!=i
        np.testing.assert_allclose(delete[i],np.average(tbl[ix],axis=0,weights=n[ix]),atol=1.e-15)
