import numpy as np
import pandas as pd
from actx.tomo_fit import calibrate,predict,folds,training,longitude,gain
from actx.matched_rank import Contrast
from actx.measure import sky_blocks
from actx.tomo_maps import signed,redshifts


def test_boundary_and_sector_assignment():
    b=14000+np.arange(60)
    k=folds(b)
    tr=training(b)
    assert not tr[k,np.arange(len(k))].any()
    np.testing.assert_allclose(longitude(b),3.+6.*np.arange(60))
    assert not tr[0,59] and not tr[11,0]
    assert (tr.sum(axis=1)==51).all()


def test_fitted_moments_and_components():
    r=np.random.default_rng(7779)
    a=pd.DataFrame(dict(ra=np.repeat(3.+6.*np.arange(60),20),dec=-3.,z=.81,source=1,Ngal=7,
                        mass=r.uniform(.47,2.,1200)))
    X=r.normal(size=(len(a),3))
    block=sky_blocks(a.ra.values,a.dec.values)
    b=np.array([.2,-.3,1.])
    y=X@b+np.sin(block)
    f=calibrate(block,X,y)
    np.testing.assert_allclose(f.beta,np.broadcast_to(b,(12,3)),atol=1.e-13)
    np.testing.assert_allclose(f.delta,0.,atol=1.e-13)
    np.testing.assert_allclose(gain(f,block,X,y)['gain'],1.,atol=1.e-13)
    y+=r.normal(size=len(a))
    d=Contrast(a)
    f=calibrate(block,X,y)
    pred=predict(f,d,a,X,y)
    component=np.stack([.37*X,.63*X],axis=1)
    check=predict(f,d,a,X,y,component)
    assert pred.names[-1]=='residual'
    np.testing.assert_allclose(pred.scores[:,-3:],check.scores[:,-3:],atol=1.e-15)
    np.testing.assert_allclose(check.scores[:,0],.37*pred.scores[:,-3],atol=1.e-15)
    e=1.e-5
    for i in [0,8,19,32,53]:
        shift=e*(np.arange(len(f.blocks))==i)
        v=(f.refit(shift)-f.refit(-shift))/(2*e)
        np.testing.assert_allclose(v,f.delta[:,i],atol=1.e-10)
        H=(X*v[folds(block)]).sum(axis=1)
        np.testing.assert_allclose(d.w@H/d.norm,pred.learned[i,-3],atol=1.e-10)


def test_spectroscopic_split():
    r=np.random.default_rng(778)
    rows=np.ones((7101,7))
    rows[:,2]=r.uniform(.4001,1.0999,len(rows))
    rows[:,3]=r.lognormal(0,.65,len(rows))
    rows[:,5]=np.arange(len(rows))%3
    j,w,t=signed(rows)
    np.testing.assert_array_equal(j,redshifts(rows[:,2]))
    np.testing.assert_allclose(np.bincount(j,w),0.,atol=1.e-12)
    assert (w[rows[:,5]==2]==0).all()
    assert (w[rows[:,5]==1]<0.).all()
    assert (w[rows[:,5]==0]>0.).all()


def test_legendre_azimuthal_means():
    from scipy.special import eval_legendre
    from actx.tomo_shifts import ringfilters,DISTANCES
    h=ringfilters(DISTANCES,600)
    for l in [0,7,49,180,600]:
        np.testing.assert_allclose(h[:,l],eval_legendre(l,np.cos(np.deg2rad(DISTANCES))),atol=3.e-11)
    np.testing.assert_allclose(h[0],1.)
