import numpy as np
import pytest

from actx import tail_composition as a


def test_shift_and_signed_contribution():
    p = np.array([[1.,4.],[-.5,2.]])
    np.testing.assert_array_equal(a.total(p), [5.,1.5])
    np.testing.assert_array_equal(a.parts(p), [[1.,4.,3.],[-.5,2.,2.5]])
    rng = np.random.default_rng(6188)
    sims = p+rng.normal(size=(999,2,2))*.1
    r1 = a.ratio(p[0],sims[:,0])
    r2 = a.ratio(p[1],sims[:,1])
    assert r1['kind']=='bounded' and r1['lo'] < .8 < r1['hi']
    assert r2['fraction'] > 1.
    weak = np.array([-1.,1.])
    r3 = a.ratio(weak,weak+sims[:,1]-p[1])
    assert r3['kind']=='outside' and np.isnan(r3['fraction'])


def test_maximum_flattens_all_terms():
    v = np.arange(12.).reshape(4,3)
    d = v+np.random.default_rng(608).normal(size=(600,4,3))
    out = list(a.confidence(v,d,[(i,j) for i in range(4) for j in range(3)]))
    np.testing.assert_allclose([o['value'] for o in out], v.ravel())
    ref = np.max(abs(d-v)/d.std(axis=0,ddof=1),axis=(1,2))
    np.testing.assert_allclose([o['critical'] for o in out], np.sort(ref)[570])
    with pytest.raises(ArithmeticError):
        list(a.confidence(v,np.zeros_like(d),[(0,0)]))
