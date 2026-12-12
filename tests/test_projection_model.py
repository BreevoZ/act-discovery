import numpy as np
from actx.projection_model import gaussian,parent,observed,interval


def test_gaussian_counterexample():
    B,M,b,m=gaussian()
    assert abs(B['K'])<1.e-10
    assert M['H']>0. and M['K']<0.
    assert b['H']>0. and b['K']>0.
    assert m['H']>0. and m['K']<0.
    for rho in [0.,.25,.5]:
        assert gaussian(0.,rho)[1]['H']==gaussian(0.,rho)[1]['K']
    assert abs(gaussian(2.,0.)[-1]['K'])<1.e-12
    assert abs(gaussian(2.,0.)[-1]['H'])<1.e-12


def test_joint_inequalities():
    r=[dict(ranking=tag,H=h,L=l,Y=1.,crossing=-h/l) for tag,h,l in
         [('M_at_B',1.,-1.),('B_at_M',2.,-.5),('M_at_count',.4,-.3)]]
    f=interval(r)
    np.testing.assert_allclose([f['lo'],f['hi']],[4/3,4.])
    assert f['at_two']
    r[-1]['Y']=-1.
    assert not interval(r)['joint']


def test_integer_cuts_and_stellar_sum():
    a=observed(parent(n=10000),1.,0.)
    assert a.Ngal.between(6,15).all()
    assert (a.bcg>=11.).all()
    assert (a.richness>=10.).all()
    assert (a.Ngal==a.satellite_count+a.field_count+1).all()
    assert (a.field_mass>=a.field_count).all()
    np.testing.assert_allclose(a.mass,np.round(10.**(-1.3)*a.richness**.97,2))
    assert abs(a.H.corr(a.L))>.07  # Selection induces an association between independent inputs.

