import numpy as np
import pandas as pd
from actx import racs_boundary as b


def test_continuous_and_jump_regressions_recover_exact_terms():
    rng=np.random.default_rng(620)
    n=1800
    z=rng.normal(size=n)
    flag=(z>=0.).astype(float)
    x=np.c_[flag,z*(1.-flag),z*flag,rng.normal(size=n)]
    truth=np.array([3.,-4.,1.,5.])
    code=rng.integers(0,20,n)
    y=x@truth+code*.2
    a=pd.DataFrame(dict(ra=rng.uniform(0.,360.,n)))
    out=dict(main=[],grid=[],delete=[])
    b.estimate(out,a,np.tile(y[:,None],(1,4)),x,code,
               dict(kind='local',case='main',band='flat',window=.03),['step','left','right'])
    h=pd.DataFrame(out['main']).query('outcome=="site"')
    np.testing.assert_allclose(h.value,truth[:3],atol=1.e-10)
    np.testing.assert_allclose(h.max_se,0.,atol=1.e-10)


def test_selection_partitions_color_and_flux():
    a=pd.DataFrame(dict(A=[-.5,-.501,.15,-1.],F=[40.,40.,21.,29.]))
    for band,ids in [('flat',[0,2]),('steep',[1,3])]:
        v,f,alpha=b.subset(a,'main',band)
        np.testing.assert_array_equal(v.index,ids)
        np.testing.assert_array_equal(alpha,a.A.values[ids])
        assert b.subset(a,'bright',band)[1].tolist()==[40.]
