import numpy as np
import pytest
from actx import mask_translation as m


def example():
    rng=np.random.default_rng(601)
    masks=[np.ones((270,43200),np.uint8)]+[np.full((270,43200),128,np.uint8) for _ in range(2)]
    pos=np.array([[138.54,126.12],[237.21,134.37],[164.11,167.22],[249.32,148.88]])
    for j,x in enumerate(m.PIXELS):
        rows=rng.integers(70,181,61)
        cols=(x+rng.integers(-153,155,len(rows)))%43200
        masks[1][rows,cols]=129
        masks[2][int(pos[j%4,1]),(x-180+int(pos[j%4,0]))%43200]=129
    masks[0][143,76]=0
    masks[0][115,-107]=0
    return masks,pos


def test_exact_offsets_and_bracketing():
    masks,pos=example()
    raw=m.raw_patch(masks,(0,-180),(269,380))
    for j,delta in enumerate(m.OFFSETS):
        x=(np.arange(380)-180-delta*120)%43200
        np.testing.assert_array_equal(raw[...,2+j],
            (masks[1][:,x]==128)&(masks[2][:,x]==128))
    chi=np.array([1200.,1997.,1602.,2018.])
    for dec in [-.25,.11]:
        result=m.evaluate(pos,chi,dec,raw)
        ref=np.stack([m.direct(x,t,dec,raw) for x,t in zip(pos,chi)])
        np.testing.assert_allclose(result,ref,atol=1.e-12,rtol=1.e-12)
        assert 0.<result[:,1].sum()<len(pos)
        assert (result[:,2:m.DIM]==0).any() and (result[:,2:m.DIM]>0).any()


def test_clear_and_invalid():
    pos=np.array([[117.5,114.3]])
    chi=np.array([1142.])
    raw=np.ones((229,238,9),np.uint8)
    np.testing.assert_array_equal(m.evaluate(pos,chi,.12,raw),1.)
    raw[...,2]=0
    out=m.evaluate(pos,chi,.12,raw)
    np.testing.assert_array_equal(out[:,[2,9,10]],0.)
    with pytest.raises(ArithmeticError):
        m.evaluate(np.array([[107.5,104.3]]),chi,.12,raw)
    with pytest.raises(ValueError):
        m.evaluate(pos,chi,.12,raw[...,:7])
    raw[44,44]=2
    with pytest.raises(ArithmeticError):
        m.evaluate(pos,chi,.12,raw)
