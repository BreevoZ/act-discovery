import numpy as np
from actx import act_filter_band as b


def test_band_sums_delete():
    rng=np.random.default_rng(11811)
    n=200
    ra=rng.uniform(0.,360.,n)
    data=b.f.Data(ra,np.ones((n,4),bool),rng.uniform(size=(n,4))<.7,
          rng.normal(size=(n,4,8)),rng.normal(size=(n,4,3)),np.ones(n,bool),np.ones(n,bool))
    data.test[:,3]=True
    obs=rng.normal(size=(data.test.sum(),6,b.P))
    rep=rng.normal(size=(b.P,20))
    x=np.column_stack([b.f.sufficient(data),b.compressed(data,obs)])
    fold=data.fold()
    q=b.f.rowsum(x,fold,5)
    ids,_,check=b.jack(x,q,fold,np.arange(n)%5,rep)
    for j,k in enumerate(ids):
        i=np.arange(n)%5!=k
        sub=b.f.Data(*(v[i] for v in vars(data).values()))
        t=obs[i[np.nonzero(data.test)[0]]]
        v=b.fit(b.f.rowsum(x[i],sub.fold(),5)[None],rep)
        b.local(sub,t,rep,v)
        np.testing.assert_allclose(check['log'][j],v['log'][0],atol=1.e-9)
