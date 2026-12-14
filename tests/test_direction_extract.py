import numpy as np
from actx import direction_extract as a


def test_envelope_and_boundaries():
    rng=np.random.default_rng(329)
    f=(rng.random((41,51))<.01).astype(np.uint8)
    m=4
    result=a.envelope(f,m)
    ref=np.lib.stride_tricks.sliding_window_view(f,(2*m+1,2*m+1))
    np.testing.assert_array_equal(result,ref.max(axis=(-1,-2)))
    delta=np.array([[4,4],[-4,4],[4,-4],[-4,-4],[0,0],[-1,0],[1,-1]])
    pack=a.pack(f,delta,m)
    for k,(dx,dy) in enumerate(delta):
        np.testing.assert_array_equal(pack&a.g.BITS[k],a.g.BITS[k]*ref[:,:,m+dy,m+dx])


def test_shift_convention():
    x=a.SHIFT[a.ORIGINAL]
    np.testing.assert_array_equal(x[:,0],a.g.mt.PIXELS)
    np.testing.assert_array_equal(x[:,1],0)
    y=a.SHIFT[1:].reshape(24,48,2,2)
    np.testing.assert_array_equal(y[:,:,0],-y[:,:,1])
    np.testing.assert_array_equal(y[:,0,1,0],-120*a.RADII)
    np.testing.assert_array_equal(y[:,24,1,1],120*a.RADII)
    assert abs(np.linalg.norm(y,axis=-1)-120*a.RADII[:,None,None]).max()<.71
