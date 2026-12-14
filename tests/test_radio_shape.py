import numpy as np
import pytest
from itertools import product
from scipy.optimize import linprog
from actx import profile_inversion as z,radio_shape as h


def test_sign_inversion_exact_order_statistic_and_ties():
    m=np.array([1.,2.,1.,4.,1.,2.])
    t=np.array([1.,-3.,4.,5.,8.,1.])
    signs=np.array(list(product((-1.,1.),repeat=len(t))))
    x=np.stack([np.zeros_like(t),t],axis=1)
    avg,empty=z.means(m,x,1000,141)
    assert len(avg)==63 and empty==1
    groups=(signs[:,::-1]>0)[1:]
    np.testing.assert_allclose(avg[:,1],(groups@t)/(groups@m))
    i,j,lo,hi,r=z.limits(avg,empty,[.25,.03])
    assert lo[1,0]==-np.inf and hi[1,0]==np.inf
    assert r.tolist()==[8,0]
    for theta in np.r_[np.arange(-5.,10.,.03125),lo[0],hi[0]]:
        obs=t-theta*m
        v=signs@obs
        p=min((v>=obs.sum()-1.e-10).mean(),(v<=obs.sum()+1.e-10).mean())
        assert (p>.125)==(lo[0,0]<=theta<=hi[0,0])


def test_mc_order_includes_identity_and_zero_mass_ties():
    m=np.ones(12)
    v=np.stack([m,np.arange(12.)],axis=1)
    draw=np.vstack(list(z.subsets(12,230,92)))
    avg,empty=z.means(m,v,230,92)
    assert empty==1+np.count_nonzero(~draw.any(axis=1))
    np.testing.assert_allclose(avg,np.stack([v[f].mean(axis=0) for f in draw if f.any()]))
    _,_,lo,hi,r=z.limits(avg,empty,[.1,.2])
    assert np.all(lo[0]<=lo[1]) and np.all(hi[0]>=hi[1])
    with pytest.raises(ValueError):
        z.means(m*0.,v,230,92)


def linear_fit(x,increasing):
    n=len(x)
    c=np.r_[np.zeros(n),1.]
    a=np.eye(n)
    bound=np.column_stack([np.vstack([a,-a]),-np.ones(2*n)])
    order=np.column_stack([(a[:-1]-a[1:])*(1 if increasing else -1),np.zeros(n-1)])
    r=linprog(c,A_ub=np.vstack([bound,order]),b_ub=np.r_[x,-x,np.zeros(n-1)],
              bounds=[(None,None)]*n+[(0,None)])
    assert r.success
    return r.fun


def test_profile_distance_matches_linear_program():
    rng=np.random.default_rng(9991)
    for n in [3,7,11]:
        i,j=np.triu_indices(n,1)
        for x in [np.arange(n),-np.arange(n),np.ones(n),*rng.normal(size=(4,n))]:
            u=x[j]-x[i]
            f=z.features(n,i,j,u,-u)
            np.testing.assert_allclose(f['distance'],min(linear_fit(x,k) for k in [True,False]),atol=1.e-10)
            assert np.isclose(max(f['depth'],f['peak']),2*f['distance'])
    i,j=np.triu_indices(4,1)
    y=np.array([3.,-5.,1.,2.])
    u=y[j]-y[i]
    r=z.features(4,i,j,u,-u)
    assert r['depth']==7. and r['dip']==1 and r['distance']==3.5


def test_group_mapping_and_truth_for_a_temperature_trough():
    cell=np.arange(60)+15000
    m=np.arange(60,dtype=float)+10.
    x=np.zeros((60,11))
    x[:,3]=-5.*m
    t=h.regroup(cell,m,x,(6,0))
    out={k:[] for k in ['main','pairs','block']}
    h.analyze(out,'test','paired',(6,0),82,t,size=2**15)
    q=out['main'][0]
    assert q['lo_distance']==2.5 and q['lo_depth']==5. and q['lo_dip']==3
    assert len(out['pairs'])==110
    _,mb,y=h.regroup(cell,m,x,(18,9))
    np.testing.assert_equal(x.sum(axis=0),y.sum(axis=0))
    assert m.sum()==mb.sum()

def test_profile_family_alerts_track_the_order_of_the_bins():
    from actx import radio_shape_calibration as c
    # Outward increases for (0,1), (0,2), (1,2).
    rises=np.array([[False,False,True],[True,False,False],[False]*3,[False]*3])
    falls=np.array([[True,False,False],[False,False,True],[True,False,False],[False]*3])
    np.testing.assert_equal(c.errors(rises,falls,3),
            [[1,1,1],[1,1,0],[1,0,0],[0,0,0]])
    x=np.ones((100,7))
    for mode in c.MODELS:
        y=c.synthetic(100,np.repeat(np.arange(10),10),np.eye(6),mode,np.random.default_rng(6))
        assert y.shape==x.shape and np.all(y[:,0]==0.)
    assert not c.trial(x,np.random.default_rng(9),2048,12).any()
    lo,hi=c.wilson(512,0)
    assert lo<=1.e-14 and 0.<hi<.01
