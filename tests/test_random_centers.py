import numpy as np
import pandas as pd
import pytest
from actx import random_centers as rc


def test_split():
    a=np.ones(1029,dtype=[('Z',float),('WEIGHT',float)])
    a['Z'][0]=.4
    a['WEIGHT'][1]=0.
    x,i=rc.selection(np.random.default_rng(821),a,'pilot')
    y,j=rc.selection(np.random.default_rng(821),a,'complement')
    np.testing.assert_array_equal(np.sort(np.r_[i,j]),np.arange(2,len(a)))
    assert x+y==len(a) and len(i)>0 and len(j)>0


def test_donors():
    donors=pd.DataFrame(dict(id=[2000,8000,7],ra=[0.,350.,.01],dec=[0.,20.,30.],
                     z=[.8,.7,.87],weight=[1.,2.,.9])).set_index('id')
    a=pd.DataFrame(dict(donor=[7,2000,8000,2000],ra=[.01,359.99,170.,180.],
                       dec=[30.,0.,-20.,0.],z=[.87,.8,.7,.8]))
    d,pos,e=rc.distances(a,donors)
    np.testing.assert_allclose(d,[0.,2.*np.sin(.3*rc.ARCMIN),2.,2.],atol=1.e-12)
    assert pos.all() and (e==0.).all()
    with pytest.raises(ValueError):
        rc.distances(a.assign(z=.5),donors)
    with pytest.raises(ValueError):
        rc.distances(a.assign(donor=5),donors)
