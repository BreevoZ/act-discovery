"""Paired areas and uncertainty from empirical RMS normalization."""
import numpy as np
import pytest
from actx import moving_mask_stats as m


def trial(seed):
    rng=np.random.default_rng(seed)
    a=dict(matrix=rng.normal(size=(20,2,8,3,3)),n=rng.integers(50,350,20),
           power=rng.uniform(80.,200.,size=(20,3)))
    for p in a.values():
        p[seed]=0
    return a


@pytest.mark.parametrize('rms',[False,True])
def test_influence(rms):
    a=trial(0)
    res=m.response(a,rms)
    def perturb(index,amount):
        w=np.ones(20)
        w[index]+=amount
        n=w@a['n']
        y=np.einsum('g,ghfij->hfij',w,a['matrix'])/n
        if rms:
            y=y/np.sqrt((w@a['power'])/n)[None,None,:,None]
        return y
    for i in [0,1,6]:
        eps=1.e-5
        diff=(perturb(i,eps)-perturb(i,-eps))/(2.*eps)
        np.testing.assert_allclose(diff,res['u'][i],atol=1.e-10)
        np.testing.assert_allclose(perturb(i,-1.),res['leave'][i],atol=1.e-12)
    assert np.all(res['u'][0]==0)


def test_pair():
    a,b=[m.response(trial(i),True) for i in [0,1]]
    keep,point,u,leave=m.interact(a,b)
    assert keep.all()
    np.testing.assert_allclose(leave[0],a['point']-b['leave'][0])
    np.testing.assert_allclose(u[0],-b['u'][0])
    np.testing.assert_allclose(u.sum(axis=0),0.,atol=1.e-16)
    np.testing.assert_allclose(point,a['point']-b['point'])
