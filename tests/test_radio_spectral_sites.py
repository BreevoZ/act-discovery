import numpy as np
import pandas as pd
import pytest
from actx import radio_spectral_sites as v


def tab():
    return pd.DataFrame(dict(x=[0,1,21000,21598],y=[3400,3400,4100,3500],
                A=[False,True,True,True],single=[False,False,True,True],
                required=[True,True,True,False]))


def test_shifted_matches_and_required_subset():
    t=tab()
    ra=np.array([[(21600.-.55)/120.,(21600.-21598.5)/120.]])
    dec=np.array([[(3400.5-7560.)/120.,(3500.5-7560.)/120.]])
    x=v.query(t,ra,dec,.5,False)
    assert x['distance'][0,0]<2.
    assert x['distance'][0,1]<1.e-7
    assert x['second'][0,0]<40.
    assert x['A'][0,0]==False
    assert v.query(t,ra,dec,0.,False)['A'][0,0]==True
    assert v.query(t,ra,dec,.5,True)['distance'][0,1]>90.


def test_out_of_area_and_remainder_partition():
    a=np.array([[True,True,True,False,False]])
    vld=np.array([[True,True,True,True,False]])
    x=dict(distance=np.array([[10.,51.,33.,55.,3.]]),second=np.array([[25.,52.,46.,60.,55.]]),
           A=a,single=~a,required=a,native=np.array([[29.,35.,20.,37.,14.]]))
    counts=v.partition(x,40.,vld,a)
    y=v.collapse(counts,vld)
    assert y['fail']==pytest.approx(1./3.)
    assert y['rest']==pytest.approx(-1./3.)
    assert y['found']==pytest.approx(2./3.)
    assert y['A']==y['found']
    assert y['several']==1.
    with pytest.raises(ArithmeticError):
        v.partition(x,40.,vld,~a)
    with pytest.raises(ValueError):
        v.collapse(counts,~vld)
