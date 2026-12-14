import pandas as pd
import numpy as np
import pytest
from actx import spt_release as r


def test_two_versions_and_direction_of_probability_difference():
    a=pd.DataFrame(dict(name=['b','a','c'],ra=[1.,2.,4.],dec=-43.,pdust=[.2,.61,.92],
                  source_type=['sync','sync','dust'],sync=[True,True,False],spectral_index_2=1.4))
    z=pd.DataFrame({'P[alpha(150,220)>1.51]':a.pdust.values,'Type':a.source_type.values,
                     'alpha(150,220)_best':1.4,'RA':a.ra.values,'DEC':-43.},index=a.name)
    for band in r.p.BANDS:
        a[f'snr_{band}_ghz']=z[f'S/N ({band} GHz)']=6.
        a[f'raw_flux_{band}_ghz']=z[f'S_raw ({band} GHz) [mJy]']=9.
    np.testing.assert_array_equal(r.discrepancy(a),[False,True,False])
    assert len(r.compare(a,z.iloc[::-1]))==9
    with pytest.raises(ValueError):
        r.compare(a,z.iloc[:2])
    with pytest.raises(AssertionError):
        r.compare(a,z.assign(Type='sync'))
