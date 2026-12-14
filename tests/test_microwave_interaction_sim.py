import numpy as np
from actx import microwave_interaction_sim as v


def test_simulator_matches_field_reduction():
    rng=np.random.default_rng(51495)
    z,w=v.draw(rng,2,cells=20,n=12)
    field=np.repeat(np.arange(20),24)
    labels=np.tile(np.repeat([0,1],12),20)
    for method,m in w.items():
        score=v.score(z,m,method=='diagonal')
        for i in range(len(z)):
            _,d,p,q=v.g.totals(field,[(labels,z[i].reshape(-1,1))],m[i].ravel(),method)
            data=v.g.results(d,p,q)[0]
            np.testing.assert_allclose(score[i,:2],[data['value'],data['se']],atol=1.e-12)
