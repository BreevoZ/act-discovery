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


def test_poisson_shared_targets():
    from actx.lrg_validation import shot
    from actx.lrg_catalog import summarize
    from actx.lrg_stats import excess,PRIMARY
    # Exactly shared points. Identical directions and opposite weights null all shot influence.
    rows=np.array([[.1,0.,.85,1.,3.,0.,1.],[.1,0.,.85,2.,1.,1.,2.],[14.,0.,.90,1.,2.,0.,1.],
                   [14.,0.,.85,6.,1.,1.,6.]])
    a=pd.DataFrame(dict(ra=[0.,0.],dec=[0.,0.],z=[.85,.85]))
    sky=Sky(rows)
    r=shot(a,np.array([.5,-.5]),rows,sky.totals,batch=2)
    assert r.shot_se.max()<1.e-12 and r.no_repeats_se.max()>.1
    z=np.array([.4,.75])
    T=sky.totals
    q=shot(a,z,rows,T,batch=2)
    x=sky.counts(a)
    expected=z@excess(x,T)[0][PRIMARY].values
    np.testing.assert_allclose(q.observed,expected,atol=1.e-12)
    # Independent Poisson multiplicities, evaluated by a finite perturbation of the weights.
    derivatives=[]
    for j in range(len(rows)):
        v=[]
        for c in [1.-1.e-6,1.+1.e-6]:
            alt=rows.copy()
            alt[j,3]*=c
            y=Sky(alt)
            v.append(z@excess(y.counts(a),summarize(alt))[0][PRIMARY].values)
        derivatives.append((v[1]-v[0])/2.e-6)
    np.testing.assert_allclose(q.shot_se,np.linalg.norm(derivatives,axis=0),atol=1.e-9)


def test_paired_recentering_and_grouping():
    from actx.lrg_center import Matches,spectra,EDGES as ZEDGES,compare_windows
    from actx.lrg_stats import excess,MAIN,RINGS
    a=pd.DataFrame(dict(id=[1,2,3],ra=[359.999,4.,48.],dec=[3.1,-6.,4.],z=[.88,.89,.8]))
    rows=[]
    for idx,(key,r,d,z) in enumerate(a.itertuples(index=False,name=None)):
        for i in range(2 if idx==1 else 1):
            rows.append([r,d+.00001*i,z-.06,1.,2.,0.,1.])
        for j in range(3):
            for u,sep in zip([-.055,-.04,-.014,.006,.019,.045],[.16,.06,.32,.07,.20,.11]):
                rows.append([r,d+sep,z+u*(1.+z),.9,2.,j,1.])
    rows=np.array(rows)
    finder=Matches(rows)
    m=finder.nearest(a)
    np.testing.assert_equal(finder.inside(m,1.),[True,False,True])
    sky=Sky(rows)
    spec=m.zs.values
    x,y=sky.counts(a),sky.counts(a.assign(z=spec))
    compare_windows(x,y)
    bins=spectra(a,spec,rows,sky.totals,batch=7)
    for t,field in enumerate([x,y]):
        values=bins[t,:,:,:,0]-bins[t,:,:,:,1]
        q=excess(field,sky.totals,rings={k:RINGS[k] for k in MAIN})[0]
        mid=.5*(ZEDGES[:-1]+ZEDGES[1:])
        for j,ring in enumerate(MAIN):
            np.testing.assert_allclose(values[:,j,abs(mid)<.025].sum(axis=1),q[ring+'_near'],atol=1.e-11)
            np.testing.assert_allclose(values[:,j,mid<-.08].sum(axis=1),q[ring+'_far_front'],atol=1.e-11)
