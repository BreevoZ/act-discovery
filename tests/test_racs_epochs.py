import numpy as np
from actx import racs_epochs as h

s=h.s


def test_two_epoch_arms_and_deletions():
    rng=np.random.default_rng(8526)
    n=510
    d=rng.uniform(-.23,.2,n)
    ra=rng.uniform(0.,36.,n)
    f=rng.normal(size=n)
    x=np.c_[abs(d),d,f,f*f]
    cell=rng.integers(0,9,n)
    on=np.maximum(d,0.)*.8+np.maximum(-d,0.)*.3+.03*f-.15*f*f+.01*cell
    off=.1*abs(d)
    names=[]
    for key in ['site','reject','inpaint','wide']:
        names.extend([key,key+'_on',key+'_off'])
    y=np.tile(np.c_[on-off,on,off],(1,4))
    t=s.Sample(np.arange(n),ra,f,d,y,x,cell,names)
    _,z=h.fit(t,(6,0))
    np.testing.assert_allclose(z['up'][:,0],.7,atol=1.e-11)
    np.testing.assert_allclose(z['down'][:,0],.2,atol=1.e-11)
    np.testing.assert_allclose(z['magnitude'][:,0],.45,atol=1.e-11)


def test_mask_support_precedes_label():
    w=dict(flags=np.array([[3,0,0,0,0,7,3,0,0],[7,7,7,3,0,0,3,0,0]]),
           distance=np.array([[2,800,800,800,800,800,2,2,2],[800]*9]))
    ok,y=s.labels(w,np.array([0,1]),'main')
    np.testing.assert_equal(ok,[True,False])
    assert y['site'][0]==.5 and y['reject'][0]==.5
    np.testing.assert_equal(s.labels(w,np.array([0,1]),'short')[0],[False,True])


def test_flow_retains_structure_label_separately_from_count(monkeypatch):
    x={'dec':np.array([-41.,-32.,-30.])}
    monkeypatch.setattr(h.b,'cuts',lambda v,k:{'code':np.array([True,True,False])})
    out={'flow':[]}
    h.flow(out,x,'M')
    assert [j['code'] for j in out['flow']]==['M','M']
    assert [j['structure'] for j in out['flow']]==[1,1]
