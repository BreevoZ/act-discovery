import numpy as np
from actx import thin_audit as a


def test_sign_projection_by_literal_products():
    rng=np.random.default_rng(378)
    n=90
    src=np.zeros((n,9))
    src[:,2]=rng.integers(0,a.m.G,n)
    pixels=rng.normal(size=(len(src),a.m.R,a.OPS))
    sign=a.c.signs(n,a.WIDTH)
    raw,j,u=a.reduce(src,pixels,sign)
    optical=rng.normal(size=(a.WIDTH,2,2))
    result=a.centered(dict(raw=raw[None],optical=optical[None],sky=j[None]),u[None])[0]
    for d in range(a.WIDTH):
        first=pixels[:,:,2*d]-pixels[:,:,-2:]@optical[d,0]
        last=pixels[:,:,2*d+1]-pixels[:,:,-2:]@optical[d,1]
        for k in range(a.m.G):
            q=src[:,2]==k
            sl=slice(k*a.m.R,(k+1)*a.m.R)
            np.testing.assert_allclose(result[d,0,sl],sign[q,d]@first[q],atol=1.e-12)
            np.testing.assert_allclose(result[d,1,sl],last[q].sum(axis=0),atol=1.e-12)


def test_fixed_operator_symmetry():
    rng=np.random.default_rng(563)
    w,l,c,x,s=rng.normal(size=(5,3,5))
    pair=.5*((w+l+c)*(x+s)+(w-l+c)*(x-s))
    np.testing.assert_allclose(pair-w*x,c*x+l*s,atol=1.e-14)
    assert a.N%a.WIDTH==0 and a.OPS<=24
