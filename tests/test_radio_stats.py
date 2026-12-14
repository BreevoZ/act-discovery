import numpy as np
import pandas as pd
import pytest
from actx import radio_stats as h


def test_controls_preserve_matching():
    t=pd.DataFrame(dict(ra=[359.9999,.005],dec=[-62.,20.]))
    for radius in [7.,10.,18.]:
        u,v=h.p.positions(*h.r.locations(t,'both'),shift=radius)
        z=dict(center=np.repeat([0,1],9),slot=np.tile(np.arange(9),2),ra=u.ravel(),
               dec=v.ravel(),source=np.arange(18))
        q=h.project(t,z,radius=radius)
        np.testing.assert_allclose(q['west'],0.,atol=1.e-8)
        np.testing.assert_allclose(q['north'],0.,atol=1.e-8)
        np.testing.assert_array_equal(h.unique(q,2),[[0,1,1],[0,1,1]])


def test_signs_and_leave_one():
    w=np.array([3.,-2.,6.,4.,2.])
    v=np.arange(5)+.5
    s=np.column_stack([v-2.,v,np.full(5,2.)])
    q=h.summary(w,s)
    assert np.isclose(q['value'],(v-2.).sum()/w.sum())
    loo=np.array([np.delete(s[:,0],k).sum()/np.delete(w,k).sum() for k in range(5)])
    assert np.isclose(q['se'],np.std(loo)*2.)
    with pytest.raises(ArithmeticError):
        h.summary(np.array([3.,-9.,6.,4.,2.]),s)


def test_two_weights_against_direct():
    t=pd.DataFrame(dict(x=np.tile([0,1,2,0,2],4),y=np.zeros(20),
                        ra=np.repeat(np.arange(4)*40.,5),dec=np.zeros(20)))
    u=np.arange(20,dtype=float)
    v=np.column_stack([u-1.,u,np.ones(20)])
    b,tot,stats=h.blocks(t,v)
    assert len(b)==4
    w,s=stats['AvB']
    assert h.summary(w,s)['value']==pytest.approx(1.-(0+2+3+4)/4.)
    w,s=stats['periodic']
    signed=np.where(t.x.values==1,-4.,5.)
    assert h.summary(w,s)['value']==pytest.approx(signed@v[:,0]/signed.sum())
