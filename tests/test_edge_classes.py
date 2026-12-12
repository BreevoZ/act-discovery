import itertools
import numpy as np
from actx.edge_classes import augmented,parts


def test_composition_given_survey_class():
    rng=np.random.default_rng(23)
    x=rng.normal(size=(6,4))
    k=np.array([3,3,6,6,6,7])
    w=np.array([.3,.1,.4,.2])
    mu,r,s=parts(x,k,w)
    a,b,coeff=augmented(x,k,w)
    expected=(a*coeff)@a.T
    residual=(b*coeff)@b.T
    np.testing.assert_allclose(mu+r,x)
    np.testing.assert_allclose((r*w)@r.T+s@s.T,residual,atol=1.e-13)
    terms=[]
    central=[]
    for p,q in itertools.product(itertools.permutations([0,1]),itertools.permutations([2,3,4])):
        i=list(p+q+(5,))
        terms.append((x[i]*w)@x[i].T)
        central.append((b[i]*coeff)@b[i].T)
    use=~np.eye(6,dtype=bool)
    np.testing.assert_allclose(np.mean(terms,axis=0)[use],expected[use],atol=1.e-13)
    np.testing.assert_allclose(np.mean(central,axis=0)[use],0.,atol=1.e-13)
    cross=(r*w)@mu.T+(mu*w)@r.T
    np.testing.assert_allclose(expected+residual+cross,(x*w)@x.T,atol=1.e-13)
