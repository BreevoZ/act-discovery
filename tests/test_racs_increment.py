import numpy as np
import pandas as pd
import pytest
from scipy.special import expit
from actx import racs_increment as m
b=m.b


def test_alignment_identity_across_slices():
    def pair(idx):
        j=np.asarray(idx)
        return dict(index=j,ref_id=j+100,ra=j+.1,dec=-j,flux=2*j,near=j+99,
                p_flux=j*3,p_near=j+120,p_compact=j%2,p_error=j/5,p_ra=j+.12,
                p_dec=-j,back=j>0,sep=j*.04,row=5*j)
    j=np.array([5,8,3])
    t=pd.DataFrame(dict(ref=j,r1=j+100,ra=j+.1,dec=-j,flux=2*j,near=j+99))
    a=b.alignment(t,[pair([2,3,8]),pair([5,6])])
    np.testing.assert_equal(a['flux'],j*3)
    with pytest.raises(ValueError,match='ambiguous'):
        b.alignment(t,[pair([2,3,8]),pair([2,5])])


def test_older_isolation():
    x=dict(back=np.array([True,True,True,False,True]),near=np.array([91.,90.,91.,91.,91.]),
           sep=np.array([10.,1.,2.,0.,10.1]),flux=np.array([4.,4.,0.,2.,1.]))
    np.testing.assert_array_equal(b.eligible(x),[1,0,0,0,0])


def test_sky_and_match_support():
    w=pd.DataFrame(dict(dec=[-42.,-40.,-32.,-29.,-36.],site=[1.,0.,1.,0.,0.],
        off=[0.]*5,act=[True,True,True,True,False],s10=[True,True,False,False,True],
        n10=[False,True,True,True,True]))
    z=b.select(w,'both')
    assert list(z.index)==[1,2] and list(z.found)==[True,False]
    assert len(b.select(w,'north'))==3 and len(b.select(w,'south'))==1


def test_fold_origin_and_shift():
    x=np.array([0.,8.,9.,17.,18.,180.,359.,360.])
    np.testing.assert_array_equal(m.partition(x,'main'),[0,0,0,0,1,0,4,0])
    np.testing.assert_array_equal(m.partition(x,'rotated'),[4,4,0,0,0,4,4,4])


def test_holdout_and_delete_do_not_enter():
    rng=np.random.default_rng(87923)
    n=180
    a=np.c_[np.ones(n),rng.normal(size=(n,4))]
    y=rng.integers(2,size=n).astype(float)
    f=np.arange(n)%5
    keep=np.arange(n)%7!=5
    pr=m.predict(a,y,f,keep)
    z=y.copy()
    z[~keep]=1.-y[~keep]
    np.testing.assert_equal(pr,m.predict(a,z,f,keep))
    z[f==2]=1.-y[f==2]
    sel=f[keep]==2
    np.testing.assert_equal(pr[:,sel],m.predict(a,z,f,keep)[:,sel])
    with pytest.raises(ValueError):
        m.predict(a,y,f,f==0)


def test_gain_is_log_ratio():
    y=np.array([1.,0.,1.])
    eta=np.array([[-.2,1.,0.],[0.,1.,2.],[.2,-1.,1.]])
    gain,data=m.scores(eta,y)
    p=expit(eta)
    q=np.where(y,p,1.-p)
    np.testing.assert_allclose(gain[0,:,0],np.log(q[2]/q[1]))
    np.testing.assert_allclose(gain[1,:,1],(p[0]-y)**2-(p[2]-y)**2)
    np.testing.assert_allclose(gain[0]+gain[2],gain[1])


def test_gain_from_nonlinear_absolute_change():
    rng=np.random.default_rng(70172)
    n=2400
    x,d=rng.normal(size=(2,n))
    a=np.column_stack([np.ones(n),x,d,abs(d)])
    y=(rng.random(n)<expit(-2.+1.7*abs(d)-.3*x)).astype(float)
    eta=m.predict(a,y,np.arange(n)%5,np.ones(n,bool))
    gain,raw=m.scores(eta,y)
    assert gain[0,:,0].mean()>.04 and gain[0,:,1].mean()>.01
