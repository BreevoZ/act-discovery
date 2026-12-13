import numpy as np
import pandas as pd
import pytest
from actx import cylinder_scales as s


def test_overlap_angle_and_length_membership():
    offsets=np.array([0.,.4,2.,4.,7.,20.,24.,26.,32.,40.,50.])
    src=pd.DataFrame(dict(ra=(359.9+offsets/60.)%360,dec=np.zeros(11),
        id=np.arange(11),weight=np.ones(11),chi=1500.+np.linspace(-3.,3.,11)))
    data={}
    for key,(r,l,b) in s.DEFS.items():
        t,checks,error=s.alternate(src,src,r,l,b)
        assert checks==len(src) and error<1.e-8
        data[key]=t
    s.nested(data)
    assert data['base'][0,6]==2.
    assert data['A6'][0,6]==3.
    data['A0'][1,0]+=1.
    with pytest.raises(AssertionError):
        s.nested(data)


def test_boundaries_never_widen():
    for key in s.cx.TAGS:
        for place in ['north','act']:
            left,right=s.boundary(key,place,24.)
            np.testing.assert_allclose(s.boundary(key,place,12.),[left,right])
            np.testing.assert_allclose(s.boundary(key,place,48.),[left+24.,right-24.])
    with pytest.raises(ValueError):
        s.boundary('cmass','other',24.)


def test_paired_slope_derivatives():
    rng=np.random.default_rng(1992)
    n=np.array([0,9,21,23,0,15,12])
    p=n*rng.uniform(.9,1.5,len(n))
    y=p[:,None]*rng.normal(size=(len(p),4))
    beta,u,loo,result,v=s.slopes(n,p,y)
    np.testing.assert_allclose(beta*np.sqrt(p.sum()/n.sum()),result)
    for k in range(len(n)):
        rescale=np.ones(len(n))
        rescale[k]+=1.e-6
        b,_,_,b2,_=s.slopes(n*rescale,p*rescale,y*rescale[:,None])
        np.testing.assert_allclose((b-beta)/1.e-6,u[k],atol=2.e-6)
        np.testing.assert_allclose((b2-result)/1.e-6,v[k],atol=2.e-6)
