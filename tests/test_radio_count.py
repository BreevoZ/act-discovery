from itertools import product
import numpy as np
from scipy.stats import poisson
from actx import radio_count as r


def build(count,y,w):
    mult=np.array(r.a.functions(count))
    return mult@np.stack([w,w*y],axis=1)


def test_poisson_exact_linear_veto_and_independent_foreground():
    x=np.arange(34)
    weight=poisson.pmf(x,1.4)
    table=build(x,7.-.63*x,weight)
    for t,v in r.response(table).items():
        np.testing.assert_allclose(v['delta'],.63*1.4*t)
        for j in range(1,5):
            np.testing.assert_allclose(v['res'+str(j)],0.,atol=1.e-12)
    q=r.adjusted(table)
    np.testing.assert_allclose(q['res_adjust'],0.,atol=1.e-12)
    outside=np.tile([5.,-8.],len(x))
    tables=build(np.repeat(x,2),outside,np.repeat(weight,2))
    for t,v in r.response(tables).items():
        np.testing.assert_allclose(v['delta'],0.,atol=1.e-12)


def test_compound_poisson_two_sources_per_host():
    x=np.arange(35)
    raw=build(2*x,x+5.,poisson.pmf(x,.25))
    for t,q in r.response(raw).items():
        np.testing.assert_allclose(q['delta'],.25*((1.-t)**2-1.))
        np.testing.assert_allclose(q['term1'],-.5*t)
        np.testing.assert_allclose(q['term2'],.25*t*t)
        np.testing.assert_allclose(q['res2'],0.,atol=1.e-12)


def test_linear_given_count_suffices_for_variance_adjustment():
    x=np.arange(5)
    raw=build(x,3.*x-1.,np.array([.8,.1,.05,.04,.01]))
    q=r.adjusted(raw)
    assert abs(q['res1'])>0.1
    for key in ['res_adjust','res_single','two_extra','many_extra']:
        np.testing.assert_allclose(q[key],0.,atol=1.e-12)
    y=x*x+1.
    q=r.adjusted(build(x,y,np.ones(5)))
    np.testing.assert_allclose(q['two_extra'],2./5.)
    np.testing.assert_allclose(q['many_extra'],18./5.)


def test_thinned_ensemble_ratio_on_ring_by_enumerating_all_subcatalogs():
    # Nine angular positions on a ring, with overlapping sets of three objects.
    v=np.array([[0,0,0],[1,0,0],[1,1,0],[1,1,0],[0,1,0],[0,1,1],
                [0,0,1],[0,0,1],[0,0,0]],int)
    field=np.array([4.,-2.,1.,6.,1.,8.,4.,.3,.4])
    raw=build(v.sum(axis=1),field,np.ones(len(field)))
    for t,stats in r.response(raw).items():
        den=num=0.
        for z in product([0,1],repeat=3):
            good=(v@z)==0
            w=t**sum(z)*(1.-t)**(3-sum(z))
            den+=w*good.sum()
            num+=w*field[good].sum()
        np.testing.assert_allclose(stats['delta'],num/den-field.mean())


def test_coefficients_against_numeric_derivatives_and_broadcast():
    x=np.arange(7)
    rng=np.random.default_rng(9531)
    w=rng.uniform(size=(5,7))
    y=rng.normal(size=(5,7))
    raw=np.stack([build(x,f,q) for f,q in zip(y,w)])
    mu,rates,mom,c=r.series(raw)
    t=0.00003
    def f(z):
        a=w*(1.-z)**x
        return (a*y).sum(axis=1)/a.sum(axis=1)
    np.testing.assert_allclose(c[:,0,0],(f(t)-f(-t))/(2*t),atol=1.e-8)
    np.testing.assert_allclose(c[:,1,0],(f(t)+f(-t)-2*f(0.))/(2*t*t),atol=1.e-6)
    for j in range(len(raw)):
        np.testing.assert_allclose(r.adjusted(raw[j])['two_extra'],r.adjusted(raw)['two_extra'][j])
