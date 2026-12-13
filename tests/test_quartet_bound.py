from itertools import permutations
import numpy as np
import pytest
from actx import quartet_bound as b


def test_bounds_and_geometry():
    rng=np.random.default_rng(909)
    n=160000
    v=rng.normal(size=(n,4))*rng.uniform(10.,2000.,(n,1))+12345.
    s=b.scores(v)
    m=b.q.marks(v,np.tile([5.,3.,2.],(n,1)))
    np.testing.assert_allclose(s['B'],60./11.*(m['P6']+7./48.*m['H']),atol=2.e-14)
    for name in b.PRIMARY+b.DIFF:
        a=s[name]
        assert abs(a.mean())<5.*a.std()/np.sqrt(n)
        if name not in b.DIFF:
            assert a.max()<=1.+1.e-12
    for theta in b.ANGLES:
        p=1.-np.cos(np.deg2rad(theta))
        for name,mult in [('pair',3),('triple',4),('cap',7)]:
            f=s['p_'+name+str(theta)]
            assert abs(f.mean()-p*mult)<5.*f.std()/np.sqrt(n)
    with pytest.raises(ValueError):
        b.scores(v[:2],angles=[30])
    with pytest.raises(ValueError):
        b.scores(np.zeros((3,4)))


def test_axes_sign_and_rotations():
    p=np.array(list(permutations(range(4))))
    for name,v in [('pair',[1.,1.,3.,3.]),('triple',[1.,2.,2.,2.])]:
        a=b.scores(-3.4*np.array(v)[p]+72.)
        for k in b.PRIMARY+[name+str(t) for t in b.ANGLES]:
            np.testing.assert_allclose(a[k],1.)
        np.testing.assert_allclose(a['p_cap15'],a['p_pair15']+a['p_triple15'])
    edge=b.scores(np.array([[1.,0.,0.,-1.]]))
    np.testing.assert_allclose(edge['B'],-19./16.)


def test_known_sharp_mixture():
    v=np.random.default_rng(45685).normal(size=(100000,4))
    v[:20000]=[0.,0.,1.,1.]
    v[20000:45000]=[0.,0.,0.,1.]
    for name,score in b.scores(v).items():
        if name in b.PRIMARY:
            assert abs(score.mean()-.45)<5.*score.std()/np.sqrt(len(v))
    x=b.q.marks(v,np.tile([1.,5.,2.],(len(v),1)))
    h=.2*.4-.25*4./15.
    assert abs(x['H'].mean()-h)<5.*x['H'].std()/np.sqrt(len(v))
