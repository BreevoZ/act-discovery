import numpy as np
from actx import disjoint_stats as s


def test_joint_ratios():
    r=np.random.default_rng(36725)
    x=r.normal(size=(40,2,len(s.d.FIELDS)))
    x[:,:,0]=r.integers(12,80,(40,2))
    b=np.arange(40)
    y=x.sum(axis=0)
    plus,minus=y[:,0]
    e=s.signed(b,x)
    ref={'S':(plus-minus)/(plus+minus),'positive_y':y[0,1]/plus,
         'change_y':y[0,1]/plus-y[1,1]/minus,'signed_y':(y[0,1]-y[1,1])/(plus+minus),
         'cib_change':(y[0,2]-y[0,1])/plus-(y[1,2]-y[1,1])/minus}
    for name,v in ref.items():
        j=e.names.index(name)
        np.testing.assert_allclose(e.value[j],v)
        np.testing.assert_allclose(e.deleted[4,j],s.signed(b[b!=4],x[b!=4]).value[j])
        dx=np.ones(len(b))
        dx[4]+=1.e-5
        slope=(s.signed(b,x*dx[:,None,None]).value[j]-v)*1.e5
        np.testing.assert_allclose(e.score[4,j],slope,atol=1.e-8)
    target=(y[0,1]-y[1,1])/(plus-minus)
    np.testing.assert_allclose(s.ratio(e,{})['ratio'],target)
    a=s.rates(b,x,(np.arange(42),np.full(42,100)))
    np.testing.assert_allclose(a.value,[(plus-minus)/4.2,(plus+minus)/4.2])
    np.testing.assert_allclose(a.deleted[-1],a.value*42./41.)


def test_exact_cancellation_unbounded():
    rng=np.random.default_rng(763)
    x=rng.normal(size=(17,2,len(s.d.FIELDS)))
    x[:,:,0]=20.
    x[:2,0,0]=[5.,35.]
    e=s.signed(np.arange(17),x)
    out=s.ratio(e,{})
    assert out['interval'] in ('all','outside') and np.isnan(out['ratio'])
