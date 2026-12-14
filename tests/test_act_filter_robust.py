import numpy as np
from actx import act_filter_robust as q


def survey():
    rng=np.random.default_rng(23321)
    n=491
    x=rng.normal(size=(n,8,8))
    ra=np.linspace(0.,359.8,n)
    d=rng.normal(size=(n,8,3))
    m=np.ones(n,bool)
    test=np.tile(np.arange(8)<4,(n,1))
    return q.f.Data(ra,~test,test,x,d,m,m)


def test_spatial_deletions_and_independent_training():
    v=survey()
    n,train,test,grids=q.trials(v)
    j=v.fold()
    width,phase,idx,blocks,lost=grids[3]
    keep=q.f.s.s.region(v.ra,width,phase)!=blocks[2]
    i=idx.start+2
    assert n[i].sum()==keep.sum()
    x=q.e.contrasts(v.x,v.d[:,:,1])
    for k in range(q.F):
        y=x[v.fit&((j!=k)&keep)[:,None]]
        np.testing.assert_allclose(y.T@y/4.,train[i*q.F+k])
    v.x[v.test]+=1.e6
    v.x[(j==1)]+=1.e4
    other=q.trials(v)[1]
    np.testing.assert_allclose(train[1],other[1],atol=2.e-8)


def test_guarded_filters_and_free_ray():
    v=survey()
    m=np.random.default_rng(1100).normal(size=(521,4))
    env=q.e.Envelope(m,.96,np.full(5,1.e-9))
    out=q.analyze(v,'all','mock',env)
    record=out['solver'][0]
    assert record['guard']<.05 and record['maxgap']<1.e-7
    assert len(out['fold'])==3*q.F and len(out['main'])==3
    for t in out['fold']:
        if t['method']!='free':
            c=np.array([t['c'+str(k)] for k in range(4)])
            assert np.max(abs(m@c))<.05
