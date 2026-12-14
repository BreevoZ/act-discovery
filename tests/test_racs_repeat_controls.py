import numpy as np
from actx import racs_repeat_controls as a


def test_displaced_anchor_denominator():
    cells=np.repeat([3,8,9],[4,5,3])
    on=np.array([1.,0,1,0,0,0,0,0,1,1,1,1])
    off=np.arange(len(on))/13.
    x=np.arange(len(on))[:,None]**[1.,2.]
    obs=a.displaced(cells,on,off,x)
    # Independent double sums of within-cell differences. Even the on-only
    # cell can contribute to a control covariance.
    expected=np.zeros((3,x.shape[1]))
    den=0.
    for k in np.unique(cells):
        i=np.flatnonzero(cells==k)
        for j in i:
            for l in i:
                for p,v in enumerate([on,off,on-off]):
                    expected[p]+=(x[j]-x[l])*(v[j]-v[l])/(2*len(i))
                den+=(on[j]-on[l])**2/(2*len(i))
    np.testing.assert_allclose(obs,expected/den)
