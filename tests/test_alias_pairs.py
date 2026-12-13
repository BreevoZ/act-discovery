"""Compare every native line bin with brute-force spherical separations."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from actx import alias_pairs as p


def fake():
    rng=np.random.default_rng(193)
    velocities=np.array([-8e3,-2100.,-1724.,-942.,-311.,-95.,50.,760.,1262.,1435.,1812.,3650.,18700.])
    target=pd.DataFrame(dict(block=[10001,10001,10002,10003],north=[1,1,1,0],
                ra=[359.995,.01,12.,68.],dec=[-20.,-20.02,5.,76.],z=[1.24,1.30,1.49,1.55]))
    rows=[]
    for a in target.itertuples():
        for line in p.LOG:
            for v in velocities:
                z=(1+a.z)*np.exp(-(line+v)/p.C)-1.
                if .4<z<1.1:
                    rows.append(dict(ra=(a.ra+rng.normal(0,.1))%360.,dec=a.dec+rng.normal(0,.22),
                                z=z,w=rng.lognormal()))
    return target,np.array([-.2,.2,.7,-.1]),pd.DataFrame(rows)


def test_native():
    t,m,r=fake()
    b=(.4,1.1)
    v=p.pairs(t,m,r,b,workers=3)
    got=v['counts']
    np.testing.assert_equal(got,p.pairs(t,m,r,b,workers=1)['counts'])
    out=np.zeros_like(got)
    proj=SkyCoord(t.ra,t.dec,unit='deg')
    ref=SkyCoord(r.ra,r.dec,unit='deg')
    theta=proj[:,None].separation(ref[None,:]).arcmin
    for i,j in zip(*np.where(theta<24.)):
        k=[0,0,1,2][i]
        ring=np.searchsorted(p.ANG,theta[i,j],side='right')-1
        x=out[k,ring]
        weight=np.array([r.w[j],r.w[j]*m[i],1.,m[i]])
        x[0]+=weight
        vel=p.C*np.log((1+t.z[i])/(1+r.z[j]))-p.LOG
        if (np.abs(vel)<3000).any():
            x[1]+=weight
        for l,d in enumerate(vel):
            start=2+l*p.SPAN
            def ok(offset):
                ln=np.log1p(t.z[i])-(p.LOG[l]+offset)/p.C
                return np.log(1.4)+2050/p.C<ln<np.log(2.1)-2050/p.C
            if ok(0) and abs(d)<2050:
                x[start+np.searchsorted(p.DV,d)-1]+=weight
            for h,s in enumerate(p.SHIFT):
                if ok(s):
                    a=abs(d-s)
                    mult=(1 if a<800 else -1 if 1250<=a<2050 else 0)
                    x[start+16+h]+=mult*weight
    np.testing.assert_allclose(out,got,atol=1.e-11)
    assert np.abs(got[:,:,2:]).sum()>0
