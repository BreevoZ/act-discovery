import numpy as np
from actx.proximity import xyz
from actx.repeat_measure import measure
from actx.dual_fields import process
from actx.repeat_forecast import sweep,metric
from actx.repeat_stats import projection


def test_repeated_measurement():
    rng=np.random.default_rng(8242)
    n=230
    z=rng.uniform(.43,.79,n)
    p=np.c_[xyz(rng.uniform(-1.,1.,n),rng.uniform(22.,24.,n)),np.log1p(z),
            rng.uniform(.2,3.,n),np.ones(n)]
    p[:,4]/=p[:,4].mean()
    a,v,e=measure(p)
    t=process(p,None)
    np.testing.assert_allclose(a,t['signal'][...,-1])
    np.testing.assert_allclose(v,t['variance'][...,-1])
    h,l,V,errors=sweep(p,None,(.4,.8),full_covariance=True)
    np.testing.assert_allclose(v,V.diagonal(axis1=-2,axis2=-1))
    assert abs(h.sum(axis=0)).max()<1.e-10 and abs(l.sum())<1.e-10
    assert (np.linalg.eigvalsh(V[:,1:,1:])>0.).all()


def test_projection_and_delete_one():
    rng=np.random.default_rng(12568)
    n=rng.integers(500,1800,21)
    x=rng.normal(size=(len(n),4,4))
    V=np.eye(4)+x@x.transpose(0,2,1)
    B=rng.normal(size=x.shape)
    models,h,info=metric(B,V,1.2)
    z=models['linear']
    y=models['no_velocity']
    u=y+.83*(z-y)+rng.normal(size=y.shape)
    for mode in ['information','count','equal']:
        a,s,g,w,t=projection(u,B,V,1.2,n,mode)
        np.testing.assert_allclose(w@((g*(z-y)).sum(axis=1)),1.)
        np.testing.assert_allclose(a['amplitude'],w@t)
        np.testing.assert_allclose(a['measured'],w@((u*g).sum(axis=1)))
        np.testing.assert_allclose(a['amplitude']-a['measured'],a['zero'])
        np.testing.assert_allclose(s.sum(),0.,atol=1.e-12)
        d=[]
        for k in range(len(n)):
            ok=np.arange(len(n))!=k
            d.append(projection(u[ok],B[ok],V[ok],1.2,n[ok],mode)[0]['amplitude'])
        np.testing.assert_allclose([a['delete_min'],a['delete_max']],[min(d),max(d)])
        if mode=='information':
            np.testing.assert_allclose(a['assignment_se'],1./np.sqrt(info.sum()))

