import numpy as np
from actx import radio_aperture as r


def test_weighted_four_populations_and_map_extract_by_enumeration():
    rng=np.random.default_rng(5326)
    n=950
    sky=rng.integers(0,8,n)
    near=rng.random(n)<.44
    group=rng.integers(-3,4,n)
    d,a=rng.random((2,n))<.42
    w=rng.uniform(.2,4.,n)
    y=rng.normal(size=(n,4,2))
    h=r.m.match(sky,[group],near,~near,w)
    g,t=r.compare(h,y,d,a)
    pred={k:np.zeros((8,2,4,2)) for k in ('all','D','A','joint')}
    mass=np.zeros(8)
    for c in range(8):
        for f in range(-3,4):
            use=(sky==c)&(group==f)
            x,b=use&near,use&~near
            if not np.any(x&~d&~a) or not np.any(b&~d&~a):
                continue
            m=1./(1./w[x].sum()+1./w[b].sum())
            mass[c]+=m
            for k,j in zip(pred,[use,~d,~a,~d&~a],strict=True):
                for i,arm in enumerate([x,b]):
                    ok=arm&j
                    pred[k][c,i]+=m*np.average(y[ok],weights=w[ok],axis=0)
    cells=g['all'].cells
    np.testing.assert_allclose(g['all'].mass,mass[cells])
    for key,v in pred.items():
        np.testing.assert_allclose(t[key][:,:,:4,1:],v[cells])
    np.testing.assert_allclose(t['exchange'],t['D_change']-t['A_change'],atol=1.e-12)
    vec=r.targets(t)
    gap=pred['all'][:,0,0]-pred['all'][:,1,0]
    avg=(pred['D'][:,:,1]-pred['A'][:,:,1]).mean(axis=1)
    np.testing.assert_allclose(vec[:,0],(gap[:,0]-gap[:,1])[cells])
    np.testing.assert_allclose(vec[:,-1],(avg[:,0]-avg[:,1])[cells])


def test_swapping_flags_reverses_exchange_and_keeps_base():
    rng=np.random.default_rng(583)
    n=500
    sky=rng.integers(0,5,n)
    near=rng.random(n)<.5
    d,a=rng.random((2,n))<.16
    h=r.m.match(sky,[],near,~near)
    y=rng.normal(size=(n,4,2))
    group,t=r.compare(h,y,d,a)
    reverse,z=r.compare(h,y,a,d)
    np.testing.assert_equal(t['all'],z['all'])
    np.testing.assert_allclose(t['exchange'],-z['exchange'])
    np.testing.assert_equal(t['D'],z['A'])
    np.testing.assert_equal(t['joint'],z['joint'])
    terms=r.profile(group['all'],t)
    assert len(terms)==8*5*3
