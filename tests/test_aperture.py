import numpy as np
from actx.aperture import H,compensate,poisson_terms,y_moments
from actx.geometry import modes
from actx.measure import R


def test_response_discards_background_and_recovers_distortion():
    r=R[:,None]
    phi=np.arange(128)*np.pi/64
    axis=.73
    e=.003
    s=.156
    size=.245
    u=size**2*(1+e)**2+s**2
    v=size**2*(1-e)**2+s**2
    g=np.exp(-.5*r**2*(np.cos(phi-axis)**2/u+np.sin(phi-axis)**2/v))
    c=modes(g+4.25)[None]
    y,resp=y_moments(None,c,sigma=np.array([s]))
    np.testing.assert_allclose(y/resp,e*np.exp(2j*axis),atol=1e-7)
    y,resp=y_moments(None,modes(4.*np.ones_like(g))[None],sigma=np.array([s]))
    np.testing.assert_allclose([y,resp],0,atol=1.e-13)


def test_mask_corrects_polynomial_angular_mixing():
    axis=.31
    x=np.arange(-130,131)*.011+.003
    grid=x[:,None]*1j+x[None,:]
    area=np.full(grid.shape,.011**2)
    mask=(abs(grid-(.54+.23j))>.18)&(abs(grid+(.85-.14j))>.21)
    idx,k,stats=compensate(grid,area,mask,.08)
    assert stats['reason']=='ok' and stats['var_x']>1
    r=abs(grid.flat[idx])
    phi=np.angle(grid.flat[idx])
    f=6+4*r+3*r**2+.2*r*np.cos(phi)+.5*np.cos(2*(phi-axis))+.8*np.sin(3*phi)
    vals=(area.flat[idx]*f)@k
    # Integral of q dA = pi h^2 beta(2,5)
    np.testing.assert_allclose(vals[0]+1j*vals[1],.5*np.pi*H**2/30*np.exp(2j*axis),atol=1e-12)
    np.testing.assert_allclose(area.flat[idx]@k,np.zeros(4),atol=3.e-13)
    assert compensate(grid,area,grid.real>0.1,.08)[2]['reason']=='coverage'


def test_factorial_correction_matches_enumeration():
    x=np.array([2+3j,1j,4,1-2j])
    r=np.array([1.,2,3,1])
    n=np.array([3,2,0,1])
    X,R,A,B=poisson_terms(n,x,r)
    xx=np.repeat(x,n)
    rr=np.repeat(r,n)
    pairs=[(i,j) for i in range(len(xx)) for j in range(len(xx)) if j!=i]
    np.testing.assert_allclose(X,sum(xx))
    np.testing.assert_allclose(R,sum(rr))
    np.testing.assert_allclose(A,sum(xx[i]*xx[j].conj() for i,j in pairs))
    np.testing.assert_allclose(B,sum(rr[i]*xx[j].conj() for i,j in pairs))
