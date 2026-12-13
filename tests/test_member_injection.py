import numpy as np
from actx import member_injection as q
from test_member_fit import toy


def test_analytic_reweighting():
    p=toy()
    r=q.audit(p)
    assert r['derivative']<2.e-7
    for x in ['coeff_error','value_error','gain_error','influence_error']:
        assert r[x]<2.e-9
    w=np.ones((5,len(p.block)))
    z=q.refits(p,w)
    np.testing.assert_array_equal(z[:,:, :,2],z[:,:,:,0]-z[:,:,:,1])
