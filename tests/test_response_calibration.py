import numpy as np
from actx.response_calibration import populations,thresholds
from actx.response_rank import variance,test_rank as rank
from actx.response_mock import population,generate
from actx.response_stats import fits


def test_null_projection_and_threshold_decisions():
    rng=np.random.default_rng(8837)
    s=rng.normal(size=(105,4,3))*.01
    s-=s.mean(axis=0)
    m=rng.normal(size=(4,3))
    cases,q=populations(m,s)
    for k,t,v in cases[:3]:
        assert np.linalg.norm(t@v)<1.e-10
    delta=(cases[0][1]-m).ravel()
    w=variance(s).reshape(len(delta),-1)
    np.testing.assert_allclose(delta@np.linalg.solve(w,delta),q)
    cuts=np.array([2.*q,.2*q,.4*q,q*1.0001])
    lo,hi=thresholds(m,s,cuts)
    assert (lo==hi).all()
    np.testing.assert_equal(lo,cuts<q)


def test_known_population_models():
    for name in ['clean','no_signal','no_gain','weak_pair','rotated','split']:
        h,b=population(name)
        c=np.eye(7)
        c[:4,4:]=np.column_stack([b,h])
        c[4:,:4]=c[:4,4:].T
        coef=fits(c[None])['both'][0]
        np.testing.assert_allclose(coef@h,np.zeros(2),atol=2.e-13)
        if name in ['no_gain','no_signal']:
            assert np.linalg.norm(coef)<1.e-10
        a=generate(name,123,600,6)
        assert np.linalg.eigvalsh(a).min()>0.

