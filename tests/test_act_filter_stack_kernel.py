import numpy as np
import pytest
from actx import act_filter_stack_kernel as s


def test_diagonal_unit_source_and_antipodes():
    where=s.w.loc(np.array([.0,180.]),np.zeros(2))
    y=np.array([[1.,1.],[1.,-1.]])
    g=s.gram(where,y,limit=43,threads=1)
    np.testing.assert_allclose(g[:-1:2],np.tile([4.,0.,0.],(22,1)),atol=1.e-10)
    np.testing.assert_allclose(g[1:-1:2],np.tile([0.,4.,0.],(22,1)),atol=1.e-10)
    np.testing.assert_allclose(g[-1],[2.,2.,0.])
    with pytest.raises(ValueError):
        s.gram(where,y[:1])


def test_mixtures_and_white_floor():
    rng=np.random.default_rng(2948)
    for _ in range(6):
        y=rng.uniform(.3,1.9,(s.MAXIMUM+2,3))
        y[-1]=[1.,.8,.65]
        b=s.bands(y)
        w=rng.dirichlet(np.ones(len(b)),size=100)
        assert s.ratio(w@b).max()<=s.ratio(b).max()
        f=s.white_floor(y[:-1],y[-1])
        assert 0.<f<1.
        np.testing.assert_allclose(s.ratio(f*y[-1]+(1.-f)*y[:-1]).max(),1.,atol=1.e-14)
        assert np.isnan(s.white_floor(y[:-1],np.ones(3)))
    with pytest.raises(ValueError):
        s.ratio(np.zeros(3))


def test_widest_with_arbitrary_lower_limit():
    rng=np.random.default_rng(9112)
    for k in [1,7,30]:
        for _ in range(30):
            y=rng.uniform(.5,1.5,size=(k,3))
            t=rng.integers(0,40)
            w=(2*np.arange(t,t+k)+1)
            a=s.widest(y,t)
            direct=[(j-i,i+t,j+t-1) for i in range(k) for j in range(i+1,k+1)
                    if s.ratio(w[i:j]@y[i:j])>=1.]
            if direct:
                assert a in direct and a[0]==max(direct)[0]
            else:
                assert a==(0,-1,-1)
