from struct import pack
import numpy as np
from actx import act_filter_precision_audit as a, act_filter_precision_kernel as k


def test_unrounded_chebyshev():
    a.check_low_edge()
    for r in (a.R,10,a.D-50):
        for m in (1,2,3,5,9,48):
            assert a.explicit(m,r,a.D)==k.coefficients(m,r)


def test_rounding_allowances():
    vals=[0.,-0.,-2.**-149,2.**-126,2.**-125,1.e-9,-.75,1.,2.5]
    ref=k.scaled(np.asarray(vals,dtype=np.float32))
    direct=list(a.integer_pair(pack('>'+str(len(vals))+'f',*vals)))
    assert direct==list(zip(*ref))
