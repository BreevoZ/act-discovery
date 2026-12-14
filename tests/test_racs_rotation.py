import numpy as np
import pytest
from actx import racs_rotation as r


def test_rotation_formula_against_determinants():
    def basis(phi):
        return np.array([[np.cos(phi),-np.sin(phi)],[np.sin(phi),np.cos(phi)]])
    def spin(m):
        return m[0,0]-m[1,1]+2.j*m[0,1]
    # Accepted FWHM quadratics are proportional to covariance.
    beam=np.diag([180.,101.])
    D=np.diag([36.,9.])
    source=basis(.31)@D@basis(.31).T
    trace=np.trace(beam+source)
    q=np.array([spin(source)/trace])
    b=np.array([spin(beam)/trace])
    ratio=np.array([np.sqrt(np.linalg.det(beam+source)/np.linalg.det(beam))])
    limit=np.array([1.15])
    lo,hi,prob,u=r.rotate(q,b,ratio,limit)
    grid=np.linspace(0.,np.pi,2001)
    mats=np.stack([basis(x) for x in grid])
    area=np.sqrt(np.linalg.det(beam+mats@D@mats.transpose(0,2,1))/np.linalg.det(beam))
    assert area.min()<limit[0]<area.max()
    np.testing.assert_allclose([lo[0],hi[0],u[0]],[area.min(),area.max(),area[500]])
    assert abs((area[:-1]>=limit).mean()-prob[0])<.001


def test_circular_and_critical_behavior():
    S=np.array([105.,201.,54.])
    params=[1.044,.045,.7]
    crit=r.crossing(S,params)
    z=np.ones(3)*.12j
    q=crit*np.array([.8,1.,1.2])
    lo,hi,p,v=r.rotate(z,z*0.,q,crit)
    np.testing.assert_allclose([lo,hi,v],[q,q,q],atol=1.e-12)
    np.testing.assert_allclose(p,[0.,1.,1.])
    with pytest.raises(ValueError):
        r.rotate(z*7.,z*2.,q,crit)
    with pytest.raises(ValueError):
        r.crossing(S,[1.,.05,1.1])
