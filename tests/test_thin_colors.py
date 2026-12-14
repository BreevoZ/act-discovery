import numpy as np
import pytest
from actx import thin_colors as c


def toy():
    rng=np.random.default_rng(8402)
    n,m=31,54
    cols=rng.normal(0.,17.,(m,2))
    chi=rng.uniform(1900.,2130.,m)
    src=np.column_stack([cols,rng.integers(0,4,m),np.arange(m),rng.uniform(.7,2.2,m),
                  chi,c.k.directions(c.cell.Patch(None,None,.3,None,None),cols)])
    rows=src[np.argsort(chi)]
    a=rows[:n]
    real=np.arange(n)%3==0
    u=np.column_stack([a[:,:2],a[:,6:],a[:,5],a[:,4],
                  np.arange(n)%3,np.where(real,np.arange(n),-1.),np.zeros((n,2))])
    return rows,u,c.signs(m),rng.normal(size=(n,2))


def brute(rows,a,weights):
    v=c.k.separation(a[2:5],rows[:,6:])
    r=2.*a[5]*np.sin(.5*v)
    sep=abs(rows[:,5]-a[5])
    sign=(sep<24.)*1.-((sep>=84.)&(sep<108.))*1.
    out=np.zeros((len(rows),2))
    for j,rmax in enumerate(c.k.al.RADII):
        inner=2.*a[5]*np.sin(1.5*c.k.ARCMIN)
        use=(r>=inner)&(r<rmax)
        den=rmax**2-inner**2
        d=(r[use]**2-inner**2)/den
        term=12.*np.sqrt(5./den)*(1.-6.*d+6.*d**2)
        out[use]+=(term*sign[use]*rows[use,4])[:,None]*c.BASIS[j]
    return weights.T@out*a[6]*c.a.m.CROSS[int(a[7]),0]


def test_both_complements():
    src,a,w,b=toy()
    value=c.fluctuations(a,src,w,b)
    for i,row in enumerate(a):
        initial=brute(src,row,np.ones((len(src),1)))[0]
        other=b[i]-initial
        for sign in [-1,1]:
            selected=1.+sign*w
            anchor=1. if row[8]<0. else selected[int(row[8]),:,None]
            expect=(other+brute(src,row,selected))*anchor
            actual=b[i]+sign*value[i,:,:2].sum(axis=1)+value[i,:,2]
            np.testing.assert_allclose(actual,expect,rtol=1.e-10,atol=1.e-10)
    np.testing.assert_array_equal(c.neighbor(a,src,-w),-value[:,:,1])
    assert np.any(value[:,:,2]!=0.)


def test_limits():
    src,a,w,b=toy()
    with pytest.raises(ValueError):
        c.signs(3000000)
    with pytest.raises(ValueError):
        c.neighbor(a,src,w[:-1])
    with pytest.raises(ArithmeticError):
        c.neighbor(a,src,w*0)
    with pytest.raises(ArithmeticError):
        c.neighbor(a,src[::-1],w)
    bad=a.copy()
    bad[:,8]=len(src)
    with pytest.raises(ValueError):
        c.fluctuations(bad,src,w,b)
