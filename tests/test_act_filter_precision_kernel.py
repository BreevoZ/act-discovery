from fractions import Fraction
from math import factorial
import numpy as np
import pytest
from actx import act_filter_precision_kernel as k


def test_rational_envelope():
    # Independent Machin bound on pi. The first omitted term has the opposite sign.
    def atan(x,n):
        return sum(Fraction((-1)**j,x**(2*j+1)*(2*j+1)) for j in range(n+1))
    pi=16*atan(5,12)-4*atan(239,3)
    assert pi<Fraction(355,113)
    for ell in (*k.EDGES,1,21500):
        r=k.envelope(ell)
        assert np.sin(ell*np.pi/43200.)**2<=r/k.GRID
        x=ell*pi/43200
        top=sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(11))
        assert top**2<=Fraction(r,k.GRID)
    with pytest.raises(ValueError):
        k.envelope(21600)


def test_ieee32_exact():
    pos=np.array([0.,-0.,2.**-149,-2.**-126,1.,-.375,1.e-6,321.],dtype='>f4')
    n,u=k.scaled(pos)
    for v,x,err in zip(pos,n,u,strict=True):
        mag=abs(float(v))
        delta=float(np.nextafter(np.float32(mag),np.float32(np.inf)))-mag
        assert Fraction(x,k.UNIT)==Fraction(float(v))
        assert Fraction(2*err,k.UNIT)==Fraction(delta)
    with pytest.raises(ValueError):
        k.scaled(pos.astype(float))
    with pytest.raises(ValueError):
        k.scaled(np.array([np.nan],dtype=np.float32))


def test_laurent_recurrence_and_passband():
    for ell in [4000,17000,20500]:
        for m in [1,2,3,8,64]:
            r=k.envelope(ell)
            w=k.coefficients(m,r)
            scale=sum(map(abs,w))
            x=np.linspace(0.,np.pi,531)
            lhs=np.cos(x[:,None]*np.arange(-m,m+1))@np.asarray([v/scale for v in w])
            rhs=np.polynomial.chebyshev.chebval((1.-np.cos(x))*k.GRID/r-1.,[0]*m+[1.])
            np.testing.assert_allclose(lhs,rhs/rhs[-1],atol=2.e-12)
    row=k.validate(255,4000)
    assert row['detected']==row['checked'] and row['false']==0
    assert row['smallest']>1.e-5


def test_exact_signs_and_radius():
    kernel=k.make(32,4000)
    idx=np.arange(-32,33)
    y=np.stack([np.cos(np.pi*idx)*2.**-23,np.zeros_like(idx)])
    evidence=kernel.evidence(k.scaled(y.astype(np.float32)),1)
    assert evidence.value[0]==kernel.norm*(1<<127)
    assert evidence.slack()[0]>0 and evidence.slack()[1]<0
    assert evidence.residual()[0]<=2.**-23
    assert evidence.residual(64)[0]<evidence.residual()[0]
    with pytest.raises(ValueError):
        evidence.slack(-1)
