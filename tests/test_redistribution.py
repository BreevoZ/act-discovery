import numpy as np
from actx.redistribution import change,center,dip,curved,RINGS,ALT,volume
from actx.redistribution_mock import forward


def test_affine_and_exact_spherical_limit():
    x=np.linspace(.34,.92,300)
    for rings in (RINGS,ALT):
        np.testing.assert_allclose(dip(rings)@center(*rings.T),0.,atol=5.e-15)
        np.testing.assert_allclose(dip(rings).sum(),0.,atol=5.e-15)
        f=change(x,rings)
        np.testing.assert_allclose(f,curved(x,np.full(len(x),1.e-8),rings),atol=1.e-14)
        np.testing.assert_allclose(f[x>=1./rings.min()],0.)
        a=x<1./rings.max()
        np.testing.assert_allclose(f[a],np.broadcast_to(x[a,None]**2,f[a].shape))


def test_redistribution_identity_and_failures():
    for rings in [RINGS,ALT]:
        for scenario in ['fixed','stable','decrement','promotion','reject']:
            r=forward(scenario,rings)
            np.testing.assert_allclose(r['residual'],0.,atol=1.e-13)
    r=forward()
    assert r['observed']>.05 and abs(r['step'])<1.e-12
    assert forward('decrement')['observed']<0.
    assert abs(forward('curved')['residual'])>.02
