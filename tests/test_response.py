"""Analytic shift tests on isolated, inversion-symmetric and distorted images."""
import numpy as np
from actx.dipole import response,determinant_terms
from actx.geometry import modes
from actx.inference import holm,ratio_se,random_sign_p


def gaussian(r, offset, ratio=1, angle=0.4, scale=.38):
    pos=(r[:,None]*np.exp(1j*np.arange(128)*2*np.pi/128)-offset)*np.exp(-1j*angle)
    return np.exp(-.5*((pos.real*ratio)**2+pos.imag**2)/scale**2)


def test_translation():
    r=(np.arange(1000)+.5)*.002
    displacement=1.e-4-.00013j
    for ratio in (1.,.5):
        im0=gaussian(r,0,ratio)
        im1=gaussian(r,displacement,ratio)
        original=modes(im0)[None]
        shifted=modes(im1)[None]
        for window in ((0,.5),(.5,1.3)):
            _,u,v=response(original,window,r)
            d,_,_=response(shifted,window,r)
            expect=u*displacement+v*displacement.conjugate()
            np.testing.assert_allclose(d,expect,rtol=3e-5)
        t=determinant_terms(shifted,(0,.5),(.5,1.3),r)
        assert abs(t['tensor'][0])<1.e-8
        if ratio==1.:
            assert abs(t['scalar'][0])<1.e-8
        else:
            assert abs(t['scalar'][0])>1.e-6


def test_moving_center_recovery():
    r=(np.arange(1000)+.5)*.002
    d=2.e-4+1j*1.e-4
    im=gaussian(r,np.where(r[:,None]<.5,0,d))
    c=modes(im)[None]
    t=determinant_terms(c,(0,.5),(.5,1.3),r)
    np.testing.assert_allclose(t['scalar']/(t['ui']*t['uo']),d,rtol=1.e-4)
    np.testing.assert_allclose(t['tensor']/(t['ui']**2*t['uo']),d,rtol=1.e-4)


def test_stats():
    p=np.array([.4,.01,.03,.025])
    np.testing.assert_allclose(holm(p),[.4,.04,.075,.075])
    v=np.arange(10,dtype=float)
    g=np.arange(10)
    mean,se=ratio_se(v,np.ones(10),g)
    np.testing.assert_allclose([mean,se],[4.5,np.std(v,ddof=1)/np.sqrt(10)])
    assert .0015 < random_sign_p(np.ones(10),draws=100000,seed=124) < .0026
    assert random_sign_p(np.zeros(10),draws=99)==1
