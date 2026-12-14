import numpy as np
import pytest
from actx import sensitivity_spectrum as s


def test_extrema_pole_and_crossings():
    r=s.Track(0.,np.array([1.,-.25]),np.array([0.,1.]))
    np.testing.assert_allclose(r.derivatives(.5),[0.,-4.])
    result=r.range(.8)
    assert result['maximum']<=.25<=result['upper']+1.e-15
    assert result['minimum']==pytest.approx(-.2)
    assert abs(result['argmax']-.5)<2.e-5
    assert result['error']<=s.DEFAULT
    assert r.witness(.251,result)==('below',None)
    assert r.witness(-1.,result)==('above',None)
    kind,t=r.witness(.148,result)
    assert kind=='cross' and abs(r.value(t)-.148)<1.e-11
    with pytest.raises(ValueError):
        r.range(1.)
    with pytest.raises(ValueError):
        r.range(.5,start=.6)
    with pytest.raises(ArithmeticError):
        r.range(.8,limit=1)


@pytest.mark.parametrize('seed',[63,119,157])
def test_multigroup_predictions_and_bounds(seed):
    rng=np.random.default_rng(seed)
    n,d,c,f=7,6,2,4
    def sym():
        x=rng.normal(size=(n,3*d,d))
        return x.transpose(0,2,1)@x
    gram,shot=sym(),sym()
    op,extra=rng.normal(size=(2,n,c,d))
    b=rng.normal(size=(n,d,f))
    first,e,lam=s.coefficients(gram,shot,b,op,extra,True)
    stop=.93/lam.max()
    t=np.linspace(-.15,stop,277)
    direct=np.array([((op-x*extra)@np.linalg.solve(gram-x*shot,b)).sum(axis=0) for x in t])
    for i in range(c):
        for j in range(f):
            r=s.Track(first[i,j],e[i,j],lam)
            np.testing.assert_allclose([r.value(x) for x in t],direct[:,i,j],atol=3.e-12)
            bnd=r.range(stop,start=t[0])
            assert direct[:,i,j].min()>=bnd['lower']-2.e-11
            assert direct[:,i,j].max()<=bnd['upper']+2.e-11
            assert bnd['error']<=s.DEFAULT


def test_constant_and_wrong_pencil():
    d=s.Track(-2.,np.zeros(5),np.zeros(5))
    assert np.isinf(d.critical)
    assert d.range(.61)['error']==0.
    assert d.witness(-2.,d.range(.6))[0]=='cross'
    with pytest.raises(ValueError):
        s.Track(1.,np.ones(2),np.array([0.,-1.]))
    with pytest.raises(ArithmeticError):
        s.generalized(np.eye(3),-np.eye(3))
    with pytest.raises(np.linalg.LinAlgError):
        s.generalized(np.zeros((3,3)),np.eye(3))
