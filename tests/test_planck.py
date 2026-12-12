import numpy as np
from scipy.special import sph_harm_y
from actx.lensing import loc,synth,taper
from actx.planck_io import ROT,galactic,verify_rotation
from actx.planck_maps import filters
from actx.scale_fields import beam


def test_galactic():
    ra=np.array([0.,0.,266.4051,192.85948,360.,10.,295.,8.4,170.1])
    dec=np.array([-89.,0.,-28.936175,27.12825,89.,-48.,50.,14.,.1])
    np.testing.assert_allclose(ROT.T@ROT,np.eye(3),atol=2.e-15)
    verify_rotation(ra,dec)
    theta,phi=galactic(ra,dec).T
    assert abs(theta[2]-np.pi/2.)<1.e-5
    assert abs(theta[3])<1.e-6
    assert min(phi[2],2*np.pi-phi[2])<1.e-5


def test_bands():
    b=filters()
    a=np.arange(len(b['long']))
    np.testing.assert_allclose(b['long'],b['middle']+b['low'],atol=1.e-14)
    np.testing.assert_allclose(b['long'],beam(a)*taper('long'))
    assert (b['to400'][400:]==0.).all() and (b['below100'][100:]==0.).all()


def test_synthesis_orientation():
    lmax=83
    a=np.zeros((lmax+1)*(lmax+2)//2,complex)
    u=galactic(np.array([.1,326.,211.,350.]),np.array([5.,42.,-30.,19.]))
    q=np.zeros(len(u))
    for j,m,b in [(4,0,.7),(23,2,2.3-1.j),(36,17,1.j),(83,81,-1.3+.1j)]:
        a[j+m*(2*lmax+1-m)//2]=b
        q+=np.real(b*sph_harm_y(j,m,*u.T))*(1 if m==0 else 2)
    np.testing.assert_allclose(synth(a,u,lmax),q,atol=4.e-8)


def test_aligned_scores():
    from types import SimpleNamespace
    from actx.planck_gap import union
    a=SimpleNamespace(names=['y','x'],scores=np.array([[3.,1.],[-3.,-1.]]),
                      block=np.array([15000,15002]),mean=np.array([0.,1.]))
    b=SimpleNamespace(names=['x'],scores=np.array([[4.],[-4.]]),
                      block=np.array([15001,15002]),mean=np.array([-2.]))
    x,z=union({'A':a,'B':b},['x'])
    np.testing.assert_allclose(x,[1.,-2.])
    np.testing.assert_allclose(z.sort_index().values,np.sqrt(2.)*np.array([[1.,0.],[0.,4.],[-1.,-4.]]))
    assert list(z.columns)==['A_x','B_x']


def test_multivariate_gap():
    from actx.planck_gap import summarize
    import pytest
    rng=np.random.default_rng(341)
    z=rng.normal(size=(100,6))@rng.normal(size=(6,6))
    z-=z.mean(axis=0)
    y=rng.normal(size=6)
    expected=y@np.linalg.solve(z.T@z,y)
    out=summarize(y,z,767,1999)
    assert out['value']==pytest.approx(expected)
    s=np.exp(rng.normal(size=6))
    b=summarize(y*s,z*s,767,1999)
    assert abs(b['value']-expected)<1.e-8 and b['p_q']==out['p_q']
    with pytest.raises(ValueError):
        summarize(y,np.column_stack([z[:,0],z[:,:5]]),437,499)



def test_raw_matches_reaggregate():
    import pandas as pd
    from actx.planck_signs import raw
    from actx.planck_analysis import designs
    n=1800
    rng=np.random.default_rng(118)
    q=pd.DataFrame(dict(ra=3.+rng.integers(0,30,n)*6.,dec=3.,z=rng.uniform(.9,.919,n),
                        source=1,Ngal=rng.integers(6,12,n),logM=rng.normal(size=n),bcg=rng.normal(11.4,.2,n)))
    f=pd.DataFrame(rng.normal(size=(n,3)))
    for _,d in designs(q):
        z=raw(q,f,d)
        np.testing.assert_allclose(z.sum(axis=0),d.evaluate(f).mean,atol=1.e-12)


def test_sign_calibration():
    import itertools
    from actx.planck_signs import whiten,simulations,calibrate
    rng=np.random.default_rng(118)
    n=9
    v=rng.normal(size=(n,4))
    z,_=whiten(v)
    u,_=whiten(np.column_stack([v,-v[:,1]]))
    w,_=whiten(v[:,:2])
    flips=np.array(list(itertools.product([1,-1],repeat=n)))
    t=np.column_stack([np.sum((flips@a)**2,axis=1) for a in (z,u,w)])
    np.testing.assert_allclose(t[:,0],t[:,1],atol=1.e-12)
    np.testing.assert_allclose(t.mean(axis=0),[4,4,2])
    q=simulations([z,u,w],499,745)
    np.testing.assert_allclose(q[0],t[0])
    prob=calibrate(t)
    assert prob['p'][0]==prob['p'][1]
    assert (prob['p']<=prob['min_p']).all()
    assert (prob['p']>=2./len(t)).all()
    np.testing.assert_allclose(calibrate(t[:,:2])['p'],calibrate(t[:,:2])['min_p'])



def test_rotated_adjoint():
    from actx.planck_window import rotate,multiplicity,adjoint,contract
    from actx.mark_window import modes
    rng=np.random.default_rng(21)
    n=16
    cap=97
    ra,dec=rng.uniform(0.,360.,n),rng.uniform(-90.,90.,n)
    w=rng.normal(size=n)
    ell,mult=modes(cap)
    np.testing.assert_equal(mult,multiplicity(cap))
    a=rng.normal(size=len(ell))+1.j*rng.normal(size=len(ell))
    a[:cap+1]=a[:cap+1].real
    h=rotate(a,cap)
    t=rng.normal(size=cap+1)
    expected=w@synth(a*t[ell],galactic(ra,dec),cap)
    v=adjoint(w,loc(ra,dec),cap)
    out=contract(v,h[None,:]*mult,ell,cap)
    np.testing.assert_allclose(out[0]@t,expected,atol=1.e-6)


def test_scan():
    import pandas as pd
    from actx.planck_window import grid
    from actx.planck_scan import calibrate_by_family,pooled
    from actx.planck_signs import calibrate
    g=grid()
    np.testing.assert_allclose(filters()['to400'],g['400'])
    assert all((g[str(i+10)]>=g[str(i)]).all() for i in range(150,591,10))
    rng=np.random.default_rng(123)
    x=rng.normal(size=(100,4))
    a,y,s=pooled(x)
    np.testing.assert_allclose(y/s,a.sum())
    np.testing.assert_allclose((a*a).sum(),1.)
    meta=pd.DataFrame(dict(direction=['a','a','b','b']*2,field=list('abababab')))
    h=rng.normal(size=(231,8))**2
    r=calibrate_by_family(h,meta)
    p=calibrate(h)
    np.testing.assert_allclose(r.p_full,p['min_p'])
    np.testing.assert_allclose(r.p,p['p'])
    assert ((r.p_full>=r.p_direction)&(r.p_direction>=r.p_field)&(r.p_field>=r.p)).all()



def test_band_normalization_and_interpolation():
    from actx.planck_power import interp,normalization
    x=np.ones(141)
    np.testing.assert_allclose(normalization(x),141.**2/(4.*np.pi))
    h=np.array([np.eye(2),np.ones((2,2)),2.*np.eye(2)])
    u=interp([40,80,120],h)
    np.testing.assert_allclose(u[60],(h[0]+h[1])/2.)
    np.testing.assert_allclose(u[0],h[0])
    assert np.linalg.eigvalsh(u).min()>=-1.e-11


def test_window_covariance_addition_theorem():
    from actx.planck_window import adjoint
    from actx.planck_gaussian import window_powers
    from scipy.special import eval_legendre
    from actx.robustness import xyz
    rng=np.random.default_rng(543)
    ra=rng.uniform(0.,360.,30)
    dec=rng.uniform(-90.,90.,30)
    w=rng.normal(size=(4,len(ra)))
    cap=32
    h=window_powers([adjoint(v,loc(ra,dec),cap) for v in w],cap)
    u=xyz(ra,dec)
    for j,row in enumerate(h):
        f=(2*j+1)/(4.*np.pi)*eval_legendre(j,u@u.T)
        np.testing.assert_allclose(row,w@f@w.T,atol=1.e-6)


def test_multifield_propagation():
    from actx.planck_gaussian import covariance,grouped,factor
    rng=np.random.default_rng(1)
    X=rng.normal(size=(15,3,3))
    H=rng.normal(size=(15,6,6))
    X=X@X.transpose(0,2,1)
    H=H@H.transpose(0,2,1)
    y=covariance(X,H)
    t=rng.normal(size=(5,15))
    t[-1]=t[1]+t[0]
    c=grouped(y,t)
    s=sum(np.kron(np.outer(b,b),np.kron(x,np.ones((2,2)))*h) for b,x,h in zip(t.T,X,H))
    np.testing.assert_allclose(c,s,atol=1.e-11)
    w=factor(c)
    np.testing.assert_allclose(w@w.T,s,atol=1.e-10)
    assert w.shape==(30,24)



def test_conditional_sky():
    from actx.planck_condition import residual
    rng=np.random.default_rng(16)
    x=rng.normal(size=(6,17))
    a=rng.normal(size=(12,6))
    w=rng.normal(size=(12,22))
    u=x@x.T
    v=a@u@a.T+w@w.T
    h,q=residual(v,u,a@u)
    np.testing.assert_allclose(h,a,atol=1.e-12)
    np.testing.assert_allclose(q,w@w.T,atol=1.e-12)

