import numpy as np
from actx import microwave_axis_match as m


def example(sign,offset,strength):
    n=len(sign)
    co=np.resize([.45,.8,.97],n)
    g=np.array(sign)
    y=offset+strength*g*co
    return dict(cell=np.zeros(n),axis=np.zeros(n),hit=np.arange(n)%2,
        sign=g,orient=np.ones((n,2)),projection=co,value=y[:,None])


def test_projected_stratum_amplitude_and_conditional_support():
    a=example([1,1,-1,1,1,-1],.2,1.3)
    b=example([1,1,1,-1,1,-1],1.2,-.1)
    code,w,x,y=m.balance(a,b,True)
    assert len(w)==1 and code[0,-1]==1
    np.testing.assert_allclose(x,1.3)
    np.testing.assert_allclose(y,-.1)
    assert np.all(w>0.)
    for d in (a,b):
        d['hit'][:]=0
    simple=m.balance(a,b,False)
    for u,v in zip(simple,m.balance(a,b,True),strict=True):
        np.testing.assert_allclose(u,v)


def test_only_active_axes_and_joint_projected_score():
    rng=np.random.default_rng(566)
    n=20
    data=dict(cell=np.arange(n),hit=np.arange(n)%2,orient=np.ones((n,2)),cosine=rng.random(n),
            image=rng.normal(size=(n,4,4,2)),sgn=np.tile([[1,-1],[0,1]],(n//2,1)))
    b=rng.normal(size=8)
    r=m.records(data,b)
    assert len(r['row'])==30
    for k,(i,j) in enumerate(zip(r['row'],r['axis'],strict=True)):
        amp=data['image'][i,:,:,j]
        f=(amp[:,0]-amp[:,2])@b[:4]/2.+amp[:,1]@b[4:]/20.
        assert r['sign'][k]==data['sgn'][i,j]
        np.testing.assert_allclose(r['value'][k,0],amp[0,0]-amp[0,2])
        assert np.isclose(r['value'][k,1],f*r['projection'][k]/np.log(2.))
