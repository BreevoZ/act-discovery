import numpy as np
import pandas as pd
import pytest
from actx import pair_field_catalog as f


def test_cap_split():
    rng=np.random.default_rng(713046)
    labels=[f.split(17,rng),f.split(21,rng)]
    expected=np.random.default_rng(713046).random(38)
    where=np.array([0,12,18,19,26,37,1])
    rows=pd.DataFrame(dict(id=np.where(where>=17,17-10**9-where,-where)-1,north=where<17))
    np.testing.assert_array_equal(f.random_label(rows,labels),np.where(expected[where]<.5,1,2))
    with pytest.raises(ArithmeticError):
        f.random_label(rows.assign(north=True),labels)


def test_normalization():
    a=pd.DataFrame(dict(list_id=[0,1,2,2,1],weight=[3.,4.,5.,6.,1.]))
    b=pd.DataFrame(dict(list_id=[0,1,1],weight=[1.,1.,1.]))
    np.testing.assert_allclose(f.factors([a,b]),[1.,4/7,4/11])
    with pytest.raises(ValueError):
        f.factors([b])
