import numpy as np
from actx import microwave_balance_sim as sim


def test_known_shift_and_confounding_gradient():
    fields=sim.skies(np.random.default_rng(461),12,fraction=1.,noise=0.)
    for kind in ['ordinary','main','center','sides','diagonal']:
        valid,value,err=sim.estimate(fields,12,kind)
        assert valid.all()
        np.testing.assert_allclose(value,7.5,atol=1.e-12)
        np.testing.assert_allclose(err,0.,atol=1.e-12)
    _,u,_=sim.estimate(fields,12,'pooled')
    assert u.max()<5.5


def test_no_physical_motion_needed():
    for x,y in zip(sim.simulate('mimic',64),sim.simulate('coupled',64)):
        assert x['target']!=y['target']
        assert x['mean']==y['mean']
        assert x['sd']==y['sd']


def test_mixed_reference_and_unequal_shapes():
    data={k:{d['method']:d for d in sim.simulate(k,160)} for k in ['coupled','shape']}
    assert abs(data['coupled']['main']['bias'])<.12
    assert data['coupled']['pooled']['bias']< -2.
    assert data['shape']['main']['bias']>.65
    assert data['shape']['center']['mean']==data['coupled']['center']['mean']
