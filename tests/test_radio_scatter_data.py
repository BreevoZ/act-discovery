import numpy as np
import pytest
from actx import radio_scatter_data as m


def test_scatter_pools_disjoint_radio_caps():
    rng=np.random.default_rng(953)
    x=rng.normal(size=(720,4,3))
    cell=rng.integers(0,12,len(x))
    clean=rng.uniform(size=len(x))<.8
    clean[cell==3]=False
    keys,mom=m.moments(cell,clean,x)
    for k,q in enumerate(keys):
        for j,ok in enumerate([cell==q,(cell==q)&clean]):
            v=x[ok]
            assert mom[k,j,0]==len(v)
            for label,h in zip(['sq','abs','sum'],[v**2,abs(v),v],strict=True):
                for l,name in enumerate(m.d.MAPS):
                    for r in range(3):
                        ix=m.SCATTER.index(f'{label}_{name}_{r}')
                        assert mom[k,j,ix]==pytest.approx(h[:,l,r].sum(),abs=1.e-10)
    with pytest.raises(ValueError):
        m.moments(cell,clean.astype(float),x)


def test_mask_codes():
    flags=np.arange(3,256,4,dtype=np.uint8)
    flux=np.arange(1.,len(flags)+1)
    z=m.mask_counts(flags,flux,flux>10.)
    np.testing.assert_array_equal(z[:,1],flux)
    for j in range(3):
        good=(flags&(4<<j)>0)&(flags&(32<<j)>0)
        np.testing.assert_equal(z[:,m.COUNT.index(f'both{j}')],good)
    with pytest.raises(ValueError):
        m.mask_counts(flags-1,flux,flux>10.)
