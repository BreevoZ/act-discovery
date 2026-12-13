import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from actx import width_xray as wx


def test_any_hit_and_secondary_redshift():
    a=pd.DataFrame(dict(ra=[0.,90.,299.,43.],dec=[35.,66.,45.,-22.],z=[.52,.86,.58,.72]))
    ra=[359.99,.02,90.1,299.112,43.026]
    dec=[35.,35.,66.,45.,-22.]
    ref=wx.Sources(wx.c.points(ra,dec),np.array([.32,.53,.85,.57,.35]),
                 np.array([.49,np.nan,.43,.55,.72]),np.array([9.,11.,7.,12.,20.]))
    out,i,j=wx.matches(a,ref)
    centers=SkyCoord(a.ra,a.dec,unit='deg')
    other=SkyCoord(ra,dec,unit='deg')
    sep=centers[:,None].separation(other[None,:]).arcmin
    np.testing.assert_array_equal(np.c_[i,j],np.argwhere(sep<3.))
    for lim,name in [(1.5,'any1p5'),(3.,'any3'),(5.,'any5')]:
        np.testing.assert_array_equal(out[name],np.any(sep<lim,axis=1))
    assert out['any3'][0]==1. and out['best'][0]==1. and list(i).count(0)==2
    np.testing.assert_array_equal(out['photo'],[1.,0.,0.,1.])
    np.testing.assert_array_equal(out['unmatched_z'],[0.,0.,0.,1.])
    np.testing.assert_array_equal(out['extent'],[1.,0.,0.,1.])


def test_rare_binary_deletion_and_linear_response():
    rng=np.random.default_rng(702)
    cells,m=12,41
    matrix=rng.normal(size=(cells,m,6))
    matrix[:,:,-1]=0.
    matrix[8,13,-1]=1.
    matrix-=matrix.mean(axis=1,keepdims=True)
    full=matrix.reshape(-1,6)
    v=wx.cs.View(np.arange(cells),np.full(cells,m,float),matrix.transpose(0,2,1)@matrix)
    e=wx.estimate(v)
    expected=np.linalg.lstsq(full[:,:-1],full[:,-1],rcond=None)[0][-1]
    np.testing.assert_allclose(e.value,[expected],atol=1.e-12)
    np.testing.assert_allclose(e.deleted[8,0],0.,atol=1.e-12)
    step=1.e-5*(np.arange(cells)==8)
    derivative=(wx.estimate(v.weights(1.+step)).value-wx.estimate(v.weights(1.-step)).value)/2.e-5
    np.testing.assert_allclose(e.score[8],derivative,atol=1.e-10)
    none=matrix.copy()
    none[:,:,-1]=0.
    v=wx.cs.View(v.block,v.n,none.transpose(0,2,1)@none)
    np.testing.assert_array_equal(wx.estimate(v).score,np.zeros((cells,1)))
