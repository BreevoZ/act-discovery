import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord
from astropy import units as u
from actx import radio_rotation as a


def test_rotations_equal_true_angular_distance():
    t=pd.DataFrame(dict(ra=[.002,179.999,15.],dec=[.1,-34.,10.],
        cra=[359.999,180.,15.],cdec=[.16,-34.05,10.]))
    x=SkyCoord(t.ra,t.dec,unit='deg')
    center=SkyCoord(t.cra,t.cdec,unit='deg')
    t['r']=x.separation(center).arcmin
    target=center[:,None].directional_offset_by(center.position_angle(x)[:,None]+
                   (11.25+np.arange(16)*22.5)*u.deg,x.separation(center)[:,None])
    tab=SkyCoord(*a.r.rotate(t),unit='deg')
    assert target.ravel().separation(tab).arcsec.max()<1.e-7


def sample():
    rng=np.random.default_rng(668)
    n=60
    m=16
    average=rng.normal(size=(n,4))
    obs=rng.normal(size=(n,4))
    field=rng.normal(size=(n,m,4))
    valid=rng.random((n,m))>.44
    allowed=a.survival(rng.integers(0,16,(n,m)),1)
    original=a.survival(rng.integers(0,16,n),1)
    original[:8]=True
    return original,obs,allowed,field,valid,average


def test_ratio_rows_by_direct_enumeration():
    v0,y0,v,y,valid,mean=sample()
    x=a.estimates(v0,y0,v,y,valid)
    def augment(row):
        return np.r_[1.,row]
    for i,mask in enumerate(valid):
        pick=np.flatnonzero(mask)
        for j in range(4):
            vf=v[i,pick,j].astype(float)
            avg=augment(y[i,pick].mean(axis=0))
            h=sum(v[i,k,j]*augment(y[i,k]) for k in pick)/len(pick)
            u=sum(v[i,k,j]*augment(y[i,l]) for k in pick for l in pick)/len(pick)**2
            np.testing.assert_allclose(x[i,:,j],[v0[i,j]*augment(y0[i]),v0[i,j]*avg,h,u],atol=1.e-13)
    with pytest.raises(ValueError):
        a.estimates(v0,y0,v,y,valid&False)


def test_constant_profiles_cancel_even_for_masked_controls():
    v0,y0,v,y,valid,mean=sample()
    x=a.estimates(v0,mean,v,mean[:,None,:]+0.*y,valid)
    p=a.project(x.sum(axis=0))
    np.testing.assert_allclose(p[4:],0.,atol=1.e-13)


def test_azimuthal_covariance_has_exact_known_response():
    v0,y0,v,y,valid,mean=sample()
    h=v[:,:,1].astype(float)
    f=np.broadcast_to((h*7.+3.)[:,:,None],y.shape)
    raw=a.estimates(v0,y0,v,f,valid)
    p=a.project(raw.sum(axis=0))
    q=(h*valid).sum(axis=1)/valid.sum(axis=1)
    assert (q>0.).any()
    # At a given center, covariance(V, 3+7V) equals 7 q(1-q).
    np.testing.assert_allclose(p[-1,1],7.*(q*(1.-q)).sum()/q.sum())
    np.testing.assert_allclose(p[-1,0],0.,atol=1.e-13)


def test_ratio_influence_and_direct_delete_one():
    v0,y0,v,y,valid,mean=sample()
    t=a.estimates(v0,y0,v,y,valid)
    i=a.influence(t)
    total=t.sum(axis=0)
    np.testing.assert_allclose(i.sum(axis=0),0.,atol=1.e-13)
    for j in [0,18,25]:
        diff=a.project(total+t[j]*1.e-5)-a.project(total-t[j]*1.e-5)
        np.testing.assert_allclose(i[j],diff/2.e-5,atol=1.e-9)
    rows=a.inference(10000+np.arange(60)%52,t,reps=85,signs=200)
    assert len(rows)==4
    assert all(x['blocks']==52 and 0.<x['p']<=x['holm']<=1. for x in rows)
    loo=np.stack([a.targets(a.project(t[np.arange(60)%52!=k].sum(axis=0))) for k in range(52)])
    np.testing.assert_allclose([x['se'] for x in rows],np.sqrt(51.)*loo.std(axis=0))


def test_radial_terms_add_to_each_global_exchange():
    v0,y0,v,y,valid,mean=sample()
    t=a.estimates(v0,y0,v,y,valid)
    tab=pd.DataFrame(dict(block=np.arange(60),r=np.linspace(0.,10.,60),dz=np.linspace(0.,1.,60)))
    out=pd.DataFrame(a.radial(tab,t,np.ones(60,bool),'toy'))
    for keys in [['core','outer'],['center','inner','near_ring','mid','far'],['compatible','other_z']]:
        s=out[out.region.isin(keys)].groupby('case').sum(numeric_only=True).loc[a.CASES]
        np.testing.assert_allclose(s['shift'],0.,atol=1.e-13)
        np.testing.assert_allclose(s['contribution'],a.project(t.sum(axis=0))[:,-1,0])
