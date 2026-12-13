import numpy as np
from actx.radius_depth_stats import relative
from scipy.stats import t as student


def test_ratio_symmetry():
    u=np.random.default_rng(318).normal(size=(81,2))*.0001
    x=np.array([.003,.0035])
    a=relative(x,u)
    b=relative(x[::-1],u[:,::-1])
    assert a['set95']=='bounded' and b['simultaneous']=='bounded'
    np.testing.assert_allclose([a[k] for k in ['ratio','left','right','lower','upper']],
        [-b[k] for k in ['ratio','right','left','upper','lower']],atol=1.e-12)
    for key in ['left','right','lower','upper']:
        q=a[key]
        w=np.array([1.-.5*q,-1.-.5*q])
        stat=abs(x@w)/np.linalg.norm(u@w)/np.sqrt(81/80.)
        alpha=.05 if key in ['left','right'] else .05/6.
        np.testing.assert_allclose(student.sf(stat,80)*2.,alpha,rtol=1.e-9)


def test_undefined_midpoint():
    u=np.random.default_rng(158).normal(size=(49,2))*.001
    a=relative(np.array([.1,-.1]),u)
    assert a['set95']=='outside' and np.isnan(a['ratio'])
    assert a['left']<0.<a['right']
