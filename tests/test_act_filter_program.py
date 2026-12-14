import numpy as np
import pytest
from actx import act_filter_program as p


def test_screening_matches_explicit():
    rng=np.random.default_rng(423)
    z=rng.normal(size=(12031,4))
    x=rng.normal(size=(89,4))
    for q in [x,x[0]+.01*x,np.zeros_like(x)]:
        i,s=p.extremes(z,q)
        np.testing.assert_allclose(s,abs(q@z.T).max(axis=1),atol=1.e-13)
        np.testing.assert_allclose(s,abs((q*z[i]).sum(axis=1)),atol=1.e-13)


def test_box_closed_form_and_coincident_facets():
    u=np.array([[1.,1.,-1.8,.7],[.1,-.3,.6,-.2],[.1,-.02,0.,.06]])/3.
    s=np.tile(np.eye(5),(len(u),1,1))
    s[:,0,1:]=-u
    s[:,1:,0]=-u
    rows=np.vstack([np.eye(4),-np.eye(4),np.zeros((1,4)),np.eye(4)+1.e-14])
    trial=p.solve(s,rows,.16)
    np.testing.assert_allclose(trial['c'],np.clip(u,-.16,.16),atol=1.e-12)
    np.testing.assert_allclose(trial['gap'],0.,atol=1.e-12)
    np.testing.assert_allclose(trial['free'],u,atol=1.e-12)


def test_primal_dual_and_shared_cuts():
    rng=np.random.default_rng(383918)
    x=rng.normal(size=(28,14,5))
    scales=np.array([1.,.2,1.,10.,.02])
    x*=scales
    s=x.swapaxes(1,2)@x
    rows=rng.normal(size=(2098,4))*scales[1:]
    obj=p.solve(s,rows,.4)
    y=obj['c']
    assert abs(y@rows.T).max()<.400000001
    np.testing.assert_allclose(np.sum((x[:,:,0]+np.einsum('ijk,ik->ij',x[:,:,1:],y))**2,axis=1)
                                /s[:,0,0],obj['power'],atol=1.e-12)
    for j in range(5):
        other=p.solve(s[j:j+1],rows[::-1],.4)
        np.testing.assert_allclose(y[j],other['c'][0],atol=1.e-10)
    with pytest.raises(ValueError):
        p.solve(s,rows,0.)
