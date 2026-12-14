import numpy as np
from actx import radio_count_targets as c


def test_pooled_conditional_covariances_and_delete_one_estimates():
    rng=np.random.default_rng(4203)
    b=rng.integers(0,18,7000)
    count=rng.poisson(.3,(len(b),3))
    count[:,2]=count[:,0]+count[:,1]
    y=rng.normal(size=(len(b),4,2))
    y[:,0,0]+=count[:,1]**2+.4*count[:,0]
    f=y[:,0,0]-y[:,0,1]
    cell,x=c.a.design(b)
    v=c.a.moments(x,y,count)
    r=c.inference(10000+cell,v,reps=399,signs=2109)
    def estimate(idx):
        q=f[idx]
        z=count[idx]
        delta=np.array([q[n==0].mean()-q.mean() for n in z.T])
        linear=-np.mean((z-z.mean(axis=0))*q[:,None],axis=0)
        return np.r_[delta-linear,delta[2]-delta[:2].sum()]
    expected=estimate(np.ones(len(b),bool))
    error=np.sqrt(len(cell)-1.)*np.std([estimate(b!=k) for k in cell],axis=0)
    np.testing.assert_allclose([s['value'] for s in r],expected,atol=1.e-12)
    np.testing.assert_allclose([s['se'] for s in r],error,atol=1.e-12)
    assert all(0.<s['p']<=s['holm']<=1. for s in r)
    p=c.pool(v,dict(sample='test',radius=2.1))
    local=c.local(v,dict(sample='test',radius=2.1))
    for tab in [p,local]:
        assert {s['region'] for s in tab}==set(c.LABELS)
        assert all(s['anchors']==len(b) for s in tab)
    i=next(s for s in p if s['term']=='delta' and s['region']=='interaction')
    np.testing.assert_allclose(i['value'],expected[-1])

def test_count_partition_uses_global_centered_score_in_every_deletion():
    from actx import radio_count_partition as p
    rng=np.random.default_rng(31033)
    count=rng.poisson(.8,1771)
    y=rng.normal(size=len(count))
    block=rng.integers(0,11,len(count))
    band=rng.random(len(count))<.27
    rows=p.basis(count,y)
    out=p.aggregate(block,rows,dict(all=count>=0,part=band))
    def local(i):
        n=count[i]
        score=(n==0)/(n==0).mean()-1.+n-n.mean()
        return np.mean((y[i]-y[i].mean())*score*band[i])
    assert abs(out[0][1]-local(block>=0))<1.e-12
    loo=np.array([local(block!=j) for j in range(11)])
    np.testing.assert_allclose([v[1] for v in out[1:]],[np.sqrt(10.)*loo.std(),loo.min(),loo.max()])
    for x,z in zip(out,p.aggregate(block,p.basis(count,y+9.),dict(all=count>=0,part=band))):
        np.testing.assert_allclose(x,z,atol=1.e-12)
