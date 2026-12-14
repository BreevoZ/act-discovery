import numpy as np
from actx import microwave_label_check as m


def test_permutations_never_change_cell():
    cell=np.array([1,2,5,1,3,4,3,3,2,8,2])
    j=m.shuffled(m.grouping(cell),np.random.default_rng(615),50)
    np.testing.assert_equal(cell[j],np.tile(cell,(50,1)))
    np.testing.assert_equal(np.sort(j,axis=1),np.tile(np.arange(len(cell)),(50,1)))
    assert len(np.unique(j,axis=0))>20


def test_permuted_scores_match_slow_model_and_include_fixed_points():
    rng=np.random.default_rng(3445)
    n=80
    d=dict(image=rng.normal(size=(n,4,2)),cell=rng.integers(0,12,n),
         label=rng.integers(0,4,n),orient=rng.choice([-1,1],size=(n,2)),cosine=rng.uniform(.5,1.,n))
    co=m.l.train(m.l.candidates(d),d['label'])
    val,null,_=m.permute(d,co,8)
    index=m.shuffled(m.grouping(d['cell']),np.random.default_rng(m.SEED),8)
    for k,x in zip(np.vstack([np.arange(n),index]),np.vstack([val,null]),strict=True):
        z=m.l.predict(m.l.candidates(d,d['image'][k]),co)
        np.testing.assert_allclose(x,m.l.gains(z,d['label']).mean(axis=0),atol=1.e-11)
    point,constant,_=m.permute(dict(d,cell=np.arange(n)),co,6)
    np.testing.assert_allclose(constant,np.tile(point,(6,1)),atol=1.e-12)


def test_blank_mean_and_clipped_probability():
    d=dict(image=np.ones((3,4,2)),blank=np.zeros((3,4,4,2)),available=np.arange(12).reshape(3,4)>=6)
    d['blank'][1,2:]=.7
    d['blank'][2]=.8
    u=m.blank(d,2)
    np.testing.assert_allclose(u['image'][:,0,0],[.7,.8])
    v=m.altered(d,'offset2')
    np.testing.assert_allclose(v['image'],u['image'])
    z=m.floor(np.array([[-5000.,-50.,0.,-np.inf]]),.01)
    np.testing.assert_allclose(np.exp(z).sum(),1.)
    assert np.exp(z).min()>.009
