import numpy as np
import pandas as pd
from actx import square_offset as d


def test_paired_coverage():
    pos=d.c.cp.c.points(np.array([.29,359.9,100.]),np.zeros(3))
    t=d.cKDTree(pos)
    ra=np.array([0.,200.,100.])
    dec=np.array([0.,0.,5.])
    keep=np.ones((len(ra),33),bool)
    keep[1,2]=False
    far=d.coverage(t,ra,dec,keep)
    assert not far[0,0] and far[1,0] and far[2,0]
    for j,off in enumerate(d.sky.RA):
        xyz=d.c.cp.c.points(ra+off/60.,dec)
        expected=(d.c.angular(xyz[:,None],pos[None,:]).min(axis=1)>20.)&keep[:,j]
        np.testing.assert_array_equal(far[:,j],expected)
    pairs=list(d.supports(keep,keep,far))
    assert len(pairs)==12
    assert all(not r[2][0] for r in pairs if r[0] in (1,3))


def test_cubic_shift_and_exact_endpoint():
    n=75
    rng=np.random.default_rng(693)
    tab=pd.DataFrame(dict(ra=50.+.1*rng.normal(size=n),dec=rng.normal(size=n),
              strict=True,z=.63,chi=1600.+rng.normal(size=n),block=12,kind=0))
    q=rng.normal(size=n)
    x=rng.normal(size=(n,2))
    centers=(x[:,0]-.35*x[:,1])[:,None,None]*np.ones((1,2,4))
    f=d.sky.RA[None,:,None,None]/60.
    cube=centers[:,None]+q[:,None,None,None]*(.1*f+.05*f**3)+x[:,None,0,None,None]*f**2
    valid=np.ones(cube.shape[:2],bool)
    tree=d.cKDTree(np.array([[-1.,0.,0.]]))
    z=d.region(tab,q,x,cube,centers,valid,valid,tree)
    np.testing.assert_allclose(z['num'][:,1,:,3],z['num'][:,1,:,0],atol=1.e-8)
    np.testing.assert_allclose(z['num'][:,1,:,2],0.,atol=1.e-8)
    np.testing.assert_allclose(z['num'][:,:,0,0,0],z['d'][:,:,0])
    np.testing.assert_allclose(z['num'][:,:,1,0,0],-.35*z['d'][:,:,1])


def test_localization_sampling_basis():
    from actx import square_offset_stats as s
    rng=np.random.default_rng(383)
    sky=rng.normal(size=(10,4,8))
    for near in [True,False]:
        raw=s.centered(sky,near)
        assert raw.shape==(10,48 if near else 32)
        np.testing.assert_allclose(raw[:,16:24],sky[:,0]-sky[:,1])
        if near:
            np.testing.assert_allclose(raw[:,40:],sky[:,0]-sky[:,3])
        np.testing.assert_allclose(raw[:,24:32],sky[:,2])


def test_paired_series():
    from actx import square_offset_stats as s
    rng=np.random.default_rng(441)
    n=96
    z=dict(block=np.array([1000*i+h for i in range(10,18) for h in range(12)]),
           n=np.full((n,4,3,3),160),d=rng.uniform(50.,80.,size=(n,4,3,2)),
           num=rng.normal(size=(n,4,3,2,4,8)))
    z['d'][:,:,0]+=40.
    rows=list(s.series(z,2,1,0))
    base=z['num'][:,2,0,0,0,0].sum()/z['d'][:,2,0,0].sum()
    sky=z['num'][:,2,1,0,:,0].sum(axis=0)/z['d'][:,2,1,0].sum()
    r={x['role']:x for x in rows if (x['field'],x['radius'])==d.OBS[0] and x['width']==6}
    np.testing.assert_allclose(r['selection']['value'],sky[0]-base)
    np.testing.assert_allclose(r['diff']['value'],sky[0]-sky[1])
    np.testing.assert_allclose(r['center_quadratic']['value'],sky[0]-sky[3])
    assert abs(r['diff']['rho_selection'])<=1.
