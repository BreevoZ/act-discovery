import numpy as np
import pandas as pd
import pytest
from actx import racs_modes_data as d


def test_checkpoint_integrity():
    a=pd.DataFrame(dict(r1=[40,42],r2=[10,3]))
    m=np.ones((2,9),bool)
    m[1,-1]=False
    y=np.zeros((2,9,4,3))
    y[m]=.3
    z=dict(field=y,r1=a.r1.values,r2=a.r2.values,valid=m,
           pixels=23000,checked=131,error=np.zeros((4,3)))
    d.validate(a,m,z)
    with pytest.raises(AssertionError):
        d.validate(a[::-1],m,z)
    y[1,-1]=.01
    with pytest.raises(ValueError):
        d.validate(a,m,z)


def test_synthetic_car_unity():
    mask=np.broadcast_to(np.array(128,dtype=np.uint8),(10320,43200))
    layers=[np.broadcast_to(np.array(c),mask.shape) for c in [.00001,370.,.00006,-.00001]]
    val,n=d.sum_modes(np.array([60.,227.]),np.array([-39.,-25.]),
                   [mask]*3,layers,d.k.design())
    np.testing.assert_allclose(val,0.,atol=1.e-8)
    assert n>2400
    with pytest.raises(ValueError):
        d.sum_modes(np.array([60.]),np.array([-39.]),
                   [mask,mask,np.broadcast_to(np.array(0),mask.shape)],layers,d.k.design())
