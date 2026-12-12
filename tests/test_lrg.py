import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from actx.lrg_catalog import Sky,EDGES,coverage,keep,area,DEPTH


def test_count_bins():
    # Include the RA discontinuity, high latitudes, matching positions, and non-unit weights.
    rng=np.random.default_rng(97534)
    a=pd.DataFrame(dict(ra=[359.9,.4,12.4,90.,192.],dec=[2.,-2.,60.,-70.1,84.],z=[.71,.88,.82,1.05,.8]))
    rows=[]
    for r,d,z in a.itertuples(index=False,name=None):
        n=800
        ra=(r+np.r_[0.,rng.uniform(-5.,5.,n-1)])%360.
        dec=d+np.r_[0.,rng.uniform(-1.5,1.5,n-1)]
        u=z+rng.uniform(-.24,.24,n)
        rows.append(np.column_stack([ra,dec,u,rng.uniform(.2,3.,n),rng.integers(1,7,n),
                                     rng.integers(0,3,n),rng.uniform(.3,.9,n)]))
    rows=np.concatenate(rows)
    sky=Sky(rows)
    ang=np.deg2rad(rows[:,:2])
    delta=.0
    for delta in [0.,-359.8,360.4]:
        b=sky.counts(a,delta=delta)
        check=np.zeros_like(b)
        for j,(r,d,z) in enumerate(a.itertuples(index=False,name=None)):
            s=np.rad2deg(angular_separation(np.deg2rad(r+delta),np.deg2rad(d),ang[:,0],ang[:,1]))*60
            t=np.digitize(s,EDGES)
            q=np.flatnonzero(t<len(EDGES))
            x=rows[q]
            v=(x[:,2]-z)/(1+z)
            w=x[:,3]
            np.add.at(check[j],(x[:,5].astype(int),t[q],np.digitize(abs(v),[.025,.08]),(v>=0).astype(int)),
                      np.column_stack([np.ones(len(x)),w,w*w,w*(x[:,4]>=3),x[:,6]]))
        np.testing.assert_allclose(b,check,atol=1.e-12)


def test_cover_split():
    x=np.zeros((3,3,len(EDGES),3,2,5))
    x[:,2,2,0,0,0]=[0.,35.,52.]
    x[:,2,6,0,0,0]=[600.,540.,60.]
    np.testing.assert_equal(keep(coverage(x)),[False,True,False])
    np.testing.assert_equal(keep(coverage(x,guard=1)),[False,False,False])
    np.testing.assert_allclose(area(8.)*DEPTH/3.,46.5421,atol=.001)


def test_redshift_sign_projection():
    from actx.lrg_stats import excess,projected,PERP,PARALLEL
    from actx.angular_analysis import regress
    rng=np.random.default_rng(921)
    v=rng.poisson(1.,(600,3,len(EDGES),3,2,5)).astype(float)
    t=np.array([4.,16.,8.])[:,None]*np.ones((1,5))
    y,r=excess(v,t)
    np.testing.assert_equal(r.out_wing.values,v[:,1,5:7,1,:,1].sum(axis=(1,2))/4)
    np.testing.assert_equal(y.in_near_front.values,v[:,0,4,0,0,1]-v[:,1,4,0,0,1]/4)
    np.testing.assert_equal(y.in_far.values,(y.in_far_front+y.in_far_back).values)
    U=rng.normal(size=(len(y),2))
    a=pd.DataFrame(dict(ra=np.repeat(np.arange(60)*5.,10),dec=1.,z=.85,source=1,logM=U[:,0],logN=U[:,1]))
    key='out_wing'
    f=pd.DataFrame({key:y[key]+U@PERP*6.})
    A=regress(a,f)
    R=projected(A,f,'test')
    rotated=a.assign(logM=U@PERP,logN=U@PARALLEL)
    B=regress(rotated,f)
    np.testing.assert_allclose(B['B'][0],[R.resid.iat[0],R.along.iat[0]],atol=1.e-12)
    np.testing.assert_allclose(np.diag(B['cov'])**.5,[R.resid_se.iat[0],R.along_se.iat[0]],atol=1.e-12)
    assert abs(R.resid.iat[0]-6.)<.3
