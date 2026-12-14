import numpy as np
from actx import act_filter_tail_smooth as s


def test_box_averages_have_the_advertised_envelope():
    th=np.r_[0.,np.geomspace(.00001,1.,120),np.linspace(1.1,np.pi,130)]
    x=np.cos(th)
    for n in [19,100,271]:
        for delta in [.006,.03,.095]:
            step=np.arange(int(np.ceil(delta*n)))
            for a in [0,n//4,n//2]:
                for idx,lo,hi in [(a-step,0.,.5),(a+step,0.,.5+delta),
                                  (n-step,1.-delta,1.),(n+step,1.,1.+delta)]:
                    p=sum(s.t.kernel(max(0,int(j)),x) for j in idx)/(n*n*len(idx))
                    h=s.averaged(np.sin(th),1.-x,n,delta,lo,hi)
                    assert np.all(abs(p)<=h+1.e-12)


def test_absolute_histogram_and_tail_ratio():
    rng=np.random.default_rng(211)
    loc=s.k.w.loc(rng.uniform(0.,360.,51),rng.uniform(-40.,-25.,51))
    y=rng.normal(size=(51,4))
    bins=s.magnitude(loc,y,4096)
    d=(y*y).sum(axis=0)
    x=s.t.xyz(loc)
    a,b=np.triu_indices(len(y),1)
    ang=np.arccos(np.clip(np.sum(x[a]*x[b],axis=1),-1.,1.))
    for j in range(4):
        z=np.histogram(ang,bins=4096,range=(0.,np.pi),weights=2.*abs(y[a,j]*y[b,j]))[0]
        np.testing.assert_allclose(z,bins[:,j],atol=1.e-10)
    worst,_,_=s.uniform(bins,d,523,.03)
    assert np.isfinite(worst).all()
    for lo,hi in [(0,531),(250,523),(375,750)]:
        x0=s.t.kernel(hi,np.cos(ang))-s.t.kernel(lo,np.cos(ang))
        q=d+(2.*x0)@(y[a]*y[b])/(hi*hi-lo*lo)
        assert np.all(q[1::2]/(s.k.BASE*q[::2])<=worst)
