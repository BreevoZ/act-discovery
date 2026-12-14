import numpy as np
import pandas as pd
import pytest
from actx import racs_survivor as m

b=m.b


def test_footprint_and_map_selections():
    f=np.full((7,9),255,dtype='u1')
    f[1,1:4]=1
    f[2,5:8]=1
    f[3,0]=3
    f[4,1:4]=3
    f[5,0]=39
    f[6,1]=3
    np.testing.assert_equal(b.d.eligible(f),[1,1,0,1,1,1,1])
    np.testing.assert_equal(b.positions(f,'main')[0],[1,0,1,0,0,1,1])
    np.testing.assert_equal(b.positions(f,'ref24')[0],[1,1,0,0,1,1,1])
    np.testing.assert_equal(b.positions(f,'four')[0],[1,0,1,0,0,1,0])
    np.testing.assert_equal(b.positions(f,'clear6')[0],[1,0,1,0,0,0,1])


def test_two_reference_radii():
    n=3
    w=pd.DataFrame(dict(ra=[0.,110.,180.],dec=-41.,D=[-.2,.1,.2],F=[30.,80.,299.],code=[0,1,1]))
    f=np.full((n,9),255,dtype='u1')
    f[0,1]=3
    y=np.broadcast_to(np.arange(9,dtype=float)[None,:,None,None],(n,9,4,3))
    z=dict(field=y,flags=f)
    _,a,_,_=b.prepare(w,z,'south','main')
    _,v,_,_=b.prepare(w,z,'south','ref24')
    np.testing.assert_allclose(a[:,2,0,0],[-3.,-2.5,-2.5])
    np.testing.assert_allclose(v[:,2,0,0],[-6.5,-6.5,-6.5])
    with pytest.raises(ValueError):
        b.design(w.assign(F=300.),'south','main')


def test_signed_arm_and_sky_reconstruction():
    rng=np.random.default_rng(93241)
    n=450
    u=rng.normal(size=n)
    x=np.c_[abs(u),u,rng.normal(size=(n,2))]
    cell=np.arange(n)%13
    on=np.repeat((3.+u-2.*abs(u)+.1*cell)[:,None],12,axis=1)
    ref=np.repeat((2.+.1*cell)[:,None],12,axis=1)
    y=np.column_stack([on,ref,on-ref])
    h,q=m.fit(x,y,cell,np.arange(n)//30,True)
    m.check(x,y,cell,h.value)
    np.testing.assert_allclose(q['size'][:,2],-2.)
    np.testing.assert_allclose(q['up'][:,2],-1.)
    np.testing.assert_allclose(q['down'][:,2],-3.)
