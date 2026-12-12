import numpy as np
import pandas as pd
from actx.planck_response import order,even,Effect,response,combine
from actx.matched_literal import direct_pairs


def test_same_target_mean():
    rng=np.random.default_rng(1398)
    n=3800
    q=pd.DataFrame(dict(ra=3.+rng.integers(0,30,n)*6.,dec=3.,z=rng.choice([.902,.904,.916],n),
                        source=1,Ngal=rng.integers(6,12,n),logM=rng.normal(size=n),bcg=rng.normal(11.4,.2,n)))
    y=pd.DataFrame(rng.normal(size=(n,3)))
    for name in ('M','M_at_B','B_at_M'):
        d=order(q,name)
        m,z=even(d,y)
        if name=='M':
            i,j,w=direct_pairs(q.assign(mass=q.logM))
            w/=w.sum()
            np.testing.assert_allclose(d.evaluate(y).mean,w@(y.values[i]-y.values[j]),atol=1.e-12)
        else:
            i,j,w=d.i,d.j,d.u
        np.testing.assert_allclose(m,w@((y.values[i]+y.values[j])/2.),atol=1.e-12)
        np.testing.assert_allclose(z.sum(axis=0),0.,atol=1.e-12)


def test_pool_and_gain():
    rng=np.random.default_rng(339)
    m=np.array([[10.,8.],[-2.,-1.6]])
    z=rng.normal(size=(100,2,2))/100.
    z-=z.mean(axis=0)
    e=Effect(m,z,np.arange(100))
    f=combine([e,Effect(m,z,np.arange(90,190))],[2.,1.])
    assert len(f.b)==190
    np.testing.assert_allclose(f.z[90:100],(2.*z[90:]+z[:10])/3.)
    h=response(f)
    np.testing.assert_allclose(h['gain'],1.25)
    np.testing.assert_allclose(h['residual'],0.,atol=1.e-10)
    assert h['lo']<1.25<h['hi'] and h['p_rank']>.99999
    def residual(v):
        return v[1,0]-v[0,0]*v[1,1]/v[0,1]
    e=.0001
    y=np.array([(residual(m+e*r)-residual(m-e*r))/(2.*e) for r in f.z])
    np.testing.assert_allclose(h['residual_se'],np.linalg.norm(y)*np.sqrt(190./189.),rtol=1.e-8)



def test_simultaneous_offsets():
    from actx.planck_shifts import adjust
    rng=np.random.default_rng(8001)
    z=rng.normal(size=(170,2))
    f=pd.DataFrame(dict(t=[1.,2.]))
    a=adjust(f,z,608,1999)
    d=adjust(f,z[:,::-1]*np.array([-3.,10.]),608,1999)
    np.testing.assert_allclose(a.critical,d.critical)
    np.testing.assert_equal(a.p_global.values,d.p_global.values)
    assert a.p_global.iloc[1]<=a.p_global.iloc[0]


def test_clearance():
    from scipy.spatial import cKDTree
    from actx.planck_holes import query
    from actx.lensing import loc
    t=cKDTree(np.array([[1.,0.,0.],[-1.,0.,0.]]))
    a=loc(np.array([0.,179.5,1.,270.,359.9]),np.array([0.,0.,0.,45.,0.]))
    np.testing.assert_allclose(query(t,a),[0.,30.,60.,5400.,6.],atol=1.e-9)



def test_partition_by_holes():
    from actx.planck_edges import split
    rng=np.random.default_rng(508)
    n=1100
    q=pd.DataFrame(dict(ra=3.+rng.integers(0,30,n)*6.,dec=3.,z=.85,
                        source=1,Ngal=rng.integers(6,12,n),logM=rng.normal(size=n)))
    d=rng.uniform(size=n)
    v=pd.DataFrame(dict(inside=(d<=.4)*1.,value=rng.normal(size=n)))
    f,p=split(q,v,d,.4)
    assert abs(f['any'][0]+f['far'][0]-1.)<1.e-12
    for key,r,t in [('far',0.,0.),('high',1.,.5),('low',-1.,.5),('both',0.,1.)]:
        np.testing.assert_allclose(f[key][1].m[0],r,atol=1.e-12)
        np.testing.assert_allclose(p[key][1].m[0],t,atol=1.e-12)
    np.testing.assert_allclose(f['any-far'][1].z,f['any'][1].z-f['far'][1].z)



def test_lag_polynomial():
    from actx.planck_fourier import orders,evaluate,multiplicity,adjoint
    from actx.planck_lags import differences
    from actx.lensing import synth,loc
    rng=np.random.default_rng(813)
    cap=47
    ix=[i*(2*cap+3-i)//2 for i in range(cap+1)]
    mult=multiplicity(cap)
    v=rng.normal(size=len(mult))+1.j*rng.normal(size=len(mult))
    v[:cap+1]=v[:cap+1].real
    ra=rng.uniform(0.,360.,20)
    dec=rng.uniform(-90.,90.,20)
    w=rng.normal(size=20)
    h=orders(adjoint(w,loc(ra,dec),cap),v*mult,ix)
    d=np.array([0.,.25,-4.,10.,123.,-180.,-359.6])
    z=evaluate(h,d)
    u=np.array([w@synth(v,loc(ra+t,dec),cap) for t in d])
    np.testing.assert_allclose(z,u,atol=1.e-6)
    np.testing.assert_allclose(differences(h,d),z-evaluate(h,-d),atol=1.e-11)


def test_lag_signs():
    from actx.planck_lags import sign_scan
    r=np.random.default_rng(232)
    z=r.normal(size=(33,3,4))
    a,b,t=sign_scan(z,499,131)
    assert np.all(a<=b)
    s,u,g=sign_scan(z[:,::-1,:]*-2.,499,131)
    np.testing.assert_allclose(a,s[::-1])
    np.testing.assert_allclose(b,u[::-1])
    np.testing.assert_allclose(t,g)

