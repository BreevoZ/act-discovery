import numpy as np
import pytest
from actx import act_filter_tail_sharp as m


def test_cosine_legendre_including_odd_even_edges():
    t=np.array([0.,.03,.728,np.pi])
    p=m.convert(np.cos(t[None,:]*np.arange(1703)[:,None]),threads=1)
    want=np.polynomial.legendre.legvander(np.cos(t),1702).T
    np.testing.assert_allclose(p,want,atol=2.e-12,rtol=1.e-12)
    with pytest.raises(ValueError):
        m.convert(np.ones((10,3)))


def test_shifted_nodes_fft_against_explicit_sum():
    rng=np.random.default_rng(12555)
    z=rng.normal(size=(17,12,4))
    where,h=m.relative_nodes(12)
    angle=(np.arange(17)[:,None]+where)*np.pi/17
    seq=angle.ravel()[None,:]*np.arange(29)[:,None]
    want=np.cos(seq)@(h@z).reshape(-1,4)
    np.testing.assert_allclose(m.cosine(z,29),want,atol=3.e-13)


def test_pair_interpolation_and_high_degrees():
    rng=np.random.default_rng(928)
    for count in [128,3932]:
        n=63
        loc=m.k.w.loc(rng.uniform(0.,360.,n),rng.uniform(-89.,89.,n))
        y=rng.normal(size=(n,4))
        a,b,c,d=m.transform(loc,y,count)
        other=m.transform(loc,y,count,*m.ALT,threads=2)[0]
        slow=m.g.transform(loc,y,count)[0]
        np.testing.assert_allclose((a-other)/b,0.,atol=1.e-10)
        np.testing.assert_allclose((a-slow)/b,0.,atol=1.e-10)
        sel=[0,4,count//2,count-1]
        direct=m.k.direct(loc,y[:,:2],sel)
        np.testing.assert_allclose(a[sel,:2],direct[:,:2],rtol=1.e-10,atol=1.e-10)
