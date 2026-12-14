import numpy as np
from actx import act_filter_robust_signal as s


def test_radial_shift_is_circular_mean():
    r=np.array([.04,.87,2.2,3.45])
    theta=np.linspace(0.,2.*np.pi,72,endpoint=False)
    for d in [.1,.5,1.5]:
        v=np.sqrt(r[:,None]**2+d**2-2.*r[:,None]*d*np.cos(theta))
        x=s.b.radial(v,17000)[:,:,0].mean(axis=1)
        np.testing.assert_allclose(x,s.radial(r,17000,offset=d),atol=1.e-12,rtol=0.)


def test_compression_and_width_shift():
    r=np.linspace(0.,s.a.CAP,102)
    for L in s.e.SEGMENTS:
        tags,m=s.family(L)
        for key in [('width',1.4),('circle',.2),('edge',L),('roll',.2)]:
            x=s.b.polys(r)@m[:,tags.index(key)]
            arg=dict(width='u',circle='offset',roll='taper')
            kwargs={} if key[0]=='edge' else {arg[key[0]]:key[1]}
            np.testing.assert_allclose(x,s.radial(r,L,**kwargs),atol=1.e-11,rtol=0.)
