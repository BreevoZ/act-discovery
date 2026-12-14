from itertools import product
import numpy as np
from actx import act_filter_stack_signal as s


def test_sitewise_policy_against_enumeration():
    rng=np.random.default_rng(19481)
    for _ in range(5):
        A=rng.uniform(.05,2.,(5,4))
        V=rng.uniform(.95,1.05,(5,4))*A
        w=rng.dirichlet(np.ones(5))
        rows=np.arange(len(w))
        vals=[(w@V[rows,idx])/(w@A[rows,idx]) for idx in product(range(4),repeat=5)]
        lo,_=s.minimum(A,V,w,'single')
        mid,idx=s.minimum(A,V,w,'vary')
        hi,_=s.minimum(A,V,w,'common')
        assert lo<=mid<=hi+1.e-14
        np.testing.assert_allclose(mid,min(vals),atol=1.e-14)
        np.testing.assert_allclose(mid,w@V[rows,idx]/(w@A[rows,idx]))


def test_augmented_support():
    rng=np.random.default_rng(713)
    h=rng.normal(size=(4121,4))*.003
    c=rng.normal(size=(21,4))
    env=s.e.Envelope(h,.84,np.zeros(5))
    np.testing.assert_allclose(s.uniform(env,c),1.+(c@h.T).min(axis=1),atol=1.e-14)
