import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord
from actx import companion_width as w


def test_spherical_neighbors_and_same_position():
    rng=np.random.default_rng(1381)
    a=SkyCoord([.01,359.98,10.,211.],[-21.,-21.,-2.,67.],unit='deg')
    b=a[np.repeat(np.arange(4),50)].directional_offset_by(
        rng.random(200)*np.pi*2,rng.random(200)**2*.008)
    ra=np.r_[a.ra.deg,b.ra.deg,.01]
    dec=np.r_[a.dec.deg,b.dec.deg,-21.]
    sample=pd.DataFrame(dict(ra=ra,dec=dec,id=10**9+np.arange(len(ra)),
                weight=rng.uniform(.7,4.,len(ra)),z=rng.uniform(.50,.55,len(ra))))
    p=SkyCoord(ra,dec,unit='deg')
    calc=w.Neighbors(sample)
    out=calc.count(sample[:4],1)
    np.testing.assert_array_equal(out,calc.count(sample[:4],3))
    for i,center in enumerate(a):
        r=center.separation(p).arcmin
        v=np.abs(w.c.C*np.log((1+sample.z.values)/(1+sample.z.values[i])))
        rows=[]
        for j,(lo,hi) in enumerate(zip(w.EDGES[:-1],w.EDGES[1:])):
            m=(r>=lo)&(r<hi)&(np.arange(len(r))!=i)
            vals=[m.sum(),sample.weight[m].sum()]
            for cut in [0.,4500.]:
                keep=m&(v>=cut)&(v<cut+1500.)
                vals.extend([keep.sum(),(keep&(v>=cut+750.)).sum(),
                             sample.weight[keep].sum(),r[keep].sum()])
            rows.append(vals)
        np.testing.assert_allclose(out[i],rows,atol=2.e-10)
    with pytest.raises(ValueError):
        calc.count(sample[:1].assign(id=77))


def test_velocity_boundaries_and_dimensions():
    dv=np.array([0.,749.99,750.01,1499.99,1500.01,4499.99,4500.01,5249.99,5250.01,
                 5999.99,6000.01])
    s=pd.DataFrame(dict(ra=[0.]+[2./60.]*(len(dv)-1),dec=0.,id=np.arange(len(dv)),
             z=1.54*np.exp(dv/w.c.C)-1.,weight=1.,block=1,tile=0,kind=0))
    t=w.Neighbors(s).count(s[:1])
    np.testing.assert_allclose(t[0,1],[10,10,3,2,3,6,4,2,4,8],atol=1.e-9)
    for far in (True,False):
        # 4500.01, 5249.99, 5250.01 and 5999.99 are in the comparison window.
        expected=4 if far else 3
        g,f,x=w.controls(s[:1],t,far=far)
        np.testing.assert_array_equal(g,[[1,10,expected,0,0]])
        np.testing.assert_array_equal(f,[2])
        np.testing.assert_array_equal(x['k_inner'],[0])
        g,f,x=w.controls(s[:1],t,far=far,wide=True)
        np.testing.assert_array_equal(g,[[1,0,0,0]])
        np.testing.assert_array_equal(x['k_inner'],[expected])
