import numpy as np
import pytest
from actx import radio_fainter as f


def fake():
    x=np.array([17.9,18.,19.,21.,25.,29.9,30.,250.,300.,400.])
    y=np.array([29.,40.,30.,32.,20.,25.,40.,250.,305.,520.])
    v=np.ones_like(x)
    return dict(n_flux=x,s_flux=y,n_error=v,s_error=v,n_compact=v,s_compact=v,cluster=11.*v,
                sep=2.*v,ra=np.zeros_like(x),dec=-33.*v,near=92.*v,mutual=v>0.)


def test_samples_are_disjoint_and_index_scale():
    z=fake()
    i=f.selected(z,'faint','main')
    np.testing.assert_equal(i,[1,2,3,4,5])
    np.testing.assert_equal(f.selected(z,'original','main'),[6,7])
    codes,x=f.design(z,i,'main','faint')
    np.testing.assert_equal(codes,[0,0,1,2,2])
    assert x[0,0]==pytest.approx(np.log(18./40.)/np.log(1400./843.)*2)
    np.testing.assert_equal(f.selected(z,'faint','isolated'),[])
    with pytest.raises(ValueError):
        f.design(z,i,'main','original')


def test_pre_post_and_control_roles():
    z=fake()
    z.update(center=np.full(10,255,np.uint8),flags=np.full((10,2,4),255,np.uint8),
             pos=np.arange(10))
    z['flags'][1,1]=1
    z['pos'][2]=-1
    z['center'][2]=3
    raw=dict(channel=np.full((10,5),255,np.uint8),field=np.zeros((10,5,4,3)))
    pre=f.rows(z,raw,'faint','main','mask')
    post=f.rows(z,raw,'faint','main','sky')
    np.testing.assert_equal(pre.index,[2,3,4,5])
    np.testing.assert_equal(pre.y[:,pre.names.index('S_gap')],[-1.,0.,0.,0.])
    np.testing.assert_equal(post.index,[1,3,4,5])
    np.testing.assert_equal(f.rows(z,raw,'faint','off12','mask').index,[1,2,3,4,5])
    assert f.describe(pre)['n']==4
