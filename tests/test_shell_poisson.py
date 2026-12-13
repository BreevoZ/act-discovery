import numpy as np
from actx import shell_poisson as z


def test_analytic():
    for case in z.CASES:
        t=z.expected(case)
        assert abs(t['forecast_residual']-t['diag_residual']-t['pair_residual'])<1.e-12
        if case in ('exchangeable','clustered'):
            assert abs(t['forecast_residual'])<1.e-12
        if case=='exchangeable':
            assert abs(t['one_field_residual'])<1.e-12
        if case=='clustered':
            assert abs(t['one_field_residual'])>.1
        if case=='shape_change':
            assert abs(t['diag_residual'])<1.e-12 and t['pair_residual']>0.


def test_conditional_injection():
    for case in z.CASES:
        t=z.simulate(case,64,30,8)
        good=t.dropna(subset=['expected'])
        assert ((good.estimate-good.expected).abs()<5*good.mc).all()
        cond=t.set_index('term').loc['conditional']
        if case=='shape_change':
            assert cond.estimate>4.*cond.mc
        else:
            assert abs(cond.estimate)<4.*cond.mc
