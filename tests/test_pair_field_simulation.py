import pytest
import numpy as np
from actx import pair_field_simulation as sim


@pytest.mark.parametrize('case',['ordinary','third','selection','member'])
def test_limit(case):
    # Check normalized signed products against the analytic expectation.
    rng=np.random.default_rng(993340)
    sums=[]
    for _ in range(8):
        w,y,o=sim.process(rng,case,25000)
        nums=np.einsum('ngi,nj,ij->g',o,y,sim.al.TRACE)
        sums.append(np.r_[nums,w.sum()])
    x,y,w=np.sum(sums,axis=0)
    np.testing.assert_allclose(np.array([x,y,x-y])/w,sim.truth(case),atol=.061)
    v,e=sim.one(rng,case)
    assert e.min()>0.
    np.testing.assert_allclose(v[0]-v[1],v[2])


def test_expected_signs():
    assert sim.truth('ordinary')[-1]==0.
    assert sim.truth('selection')[-1]<0.
    assert sim.truth('member')[-1]>0.
    assert sim.truth('third')[-1]>0.
