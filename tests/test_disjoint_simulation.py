from itertools import product
import numpy as np
from actx import disjoint_simulation as sim


def test_complete_reflection_invariant():
    rng=np.random.default_rng(31861)
    # A finite sum over signs gives exact cancellation even at unequal scales.
    for width in rng.uniform(30.,3500.,size=(120,4)):
        v=np.array(list(product([-1.,1.],repeat=4)))*width
        assert sim.terms(v,750.,2500.)[0].sum()==0.
        v[:,3]=800.
        assert sim.terms(v,750.,2500.)[0].sum()==0.


def test_projection_and_cancellation():
    t=sim.simulate(reps=80000,batch=10000)
    for r in t.itertuples():
        if r.model in ['iid','unequal','one_exception','shuffled_pairs']:
            assert abs(r.value)<4.5*r.mcse
        if r.model=='independent_pairs':
            assert r.value>.9
