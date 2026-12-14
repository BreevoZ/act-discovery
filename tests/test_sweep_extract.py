import numpy as np
from actx import sweep_extract as x


def test_coverage():
    r=np.random.default_rng(1353)
    bad=r.random((72,63))<.06
    for margin in [0,1,5,19]:
        expect=np.zeros((72,63-2*margin),np.uint8)
        for i in range(2*margin+1):
            expect|=bad[:,i:i+expect.shape[1]]
        np.testing.assert_array_equal(x.envelope(bad,margin),expect)


def test_symmetric():
    assert set(x.SWEEP)==set(-x.SWEEP)
    assert set(x.SWEEP[x.FRESH])==set(-x.SWEEP[x.FRESH])
    for j in range(6):
        d=x.DISTANCE[:,j]
        assert np.count_nonzero(d<60)==20
        assert np.count_nonzero((d<60)&x.FRESH)==10
    np.testing.assert_array_equal(x.PIXELS[:7],x.g.mt.PIXELS)
    a=np.random.default_rng(312).integers(0,2,size=(17,2*x.MARGIN+10),dtype=np.uint8)
    for pos in [0,34,245]:
        pixels=x.PIXELS[pos:pos+7]
        out=x.pack(a,pixels)
        for k,v in enumerate(pixels):
            np.testing.assert_array_equal((out>>k)&1,a[:,x.MARGIN+v:x.MARGIN+v+10])
