import numpy as np
from actx import width_union_stats as q


def test_hidden_counts_and_shared_centers():
    t=q.simulation(draws=256,n=2048,seed=30218).set_index('model')
    assert np.all(abs(t.population-t.average)<5*t.mcse)
    assert t.loc['exact','population']==0.
    np.testing.assert_allclose(t.loc['uninformative','population'],t.loc['unadjusted','population'])
    assert 0<t.loc['noisy','population']<t.loc['unadjusted','population']
    assert t.loc['shared','population']>.02
