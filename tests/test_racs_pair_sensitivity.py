import numpy as np
from scipy.stats import t
from actx import racs_pair_sensitivity as a


def test_matrix_intervals_match_deleting_every_region():
    rng=np.random.default_rng(28742)
    ra=rng.uniform(0.,360.,123)
    mat=rng.normal(size=(11,len(ra)))+2.
    p,low,high=a.limits(a.grids(ra),mat)
    limits=[]
    for width,phase in a.d.d.s.GRID:
        reg=a.d.d.s.s.region(ra,width,phase)
        ids=np.unique(reg)
        samples=np.array([mat[:,reg!=j].mean(axis=1) for j in ids])
        limits.append(t.isf(.025,len(ids)-1)*np.sqrt(len(ids)-1)*samples.std(axis=0))
    np.testing.assert_allclose(p,mat.mean(axis=1))
    np.testing.assert_allclose(high-p,np.max(limits,axis=0))
    np.testing.assert_allclose(p-low,np.max(limits,axis=0))


def test_model_moves_toward_stationary_core():
    x,y=a.displacement(.25)
    assert 0.<y<x<.25
    def fraction(nu):
        return .25*(nu/.8875)**(-.85)/(.75+.25*(nu/.8875)**(-.85))
    np.testing.assert_allclose([x,y],[fraction(.8875)-fraction(k) for k in [20.,1.3675]])
    assert .25-x<.14
