import numpy as np
import pytest
from actx import inverse_kernel as m


def sample(seed=2683):
    rng=np.random.default_rng(seed)
    n=13
    shape=(169,179)
    xy=np.column_stack([rng.uniform(68,110,n),rng.uniform(66,101,n)])
    chi=rng.uniform(2100.,2310.,n)
    chi[:5]=[2220.,2225.,2123.,2142.,2230.]
    flag=rng.choice([0,1,2],shape,p=[.08,.71,.21]).astype(np.uint8)
    patch=m.k.cell.Patch(xy[:8],chi[:8],-.24,flag,rng.normal(size=shape+(5,)))
    src=np.column_stack([xy,rng.integers(0,4,n),np.arange(n),
                       rng.uniform(.75,2.8,n),chi,m.k.directions(patch,xy)])
    order=np.argsort(chi)
    rows=src[order]
    a=src[:8]
    anchors=np.column_stack([a[:,:2],a[:,6:],a[:,5],a[:,4],[0]*5+[1,2,2],
             np.r_[np.argsort(order)[:5],[-1]*3],rng.normal(size=(8,2))])
    coeff=m.k.profile(m.k.cell.rings(patch.measure()),np.ones((8,1)))
    sign=m.c.signs(n,m.D,seed+12)
    return patch,rows,anchors,coeff,sign


def optical(rows,a):
    # Direct real neighbor kernel. The remaining random contribution is held fixed.
    r=m.k.separation(a[2:5],rows[:,6:])
    rho=2.*a[5]*np.sin(.5*r)
    hole=2.*a[5]*np.sin(1.5*m.k.ARCMIN)
    sep=abs(rows[:,5]-a[5])
    s=(sep<24.)*1.-((sep>=84.)&(sep<108.))*1.
    result=np.zeros(2)
    for j,limit in enumerate([8.,12.,16.]):
        use=(rho>=hole)&(rho<limit)
        den=limit**2-hole**2
        u=(rho[use]**2-hole**2)/den
        x=12.*np.sqrt(5./den)*(1.-6.*u+6.*u**2)
        result+=((s[use]*rows[use,4])@x)*a[6]*m.k.BASIS[j]
    return result


def literal(patch,rows,anchors,coef):
    use=np.ones((len(anchors),1))
    label,raw,_=m.k.direct(patch,rows,anchors,use,coef)
    return label[:,0].sum(axis=1),raw[0,:,:,0].reshape(2,m.P)


def test_retained_only_projection_and_mean():
    patch,rows,a,coef,sign=sample()
    random=a[:5,9:].copy()
    for j in range(5):
        a[j,9:]+=optical(rows,a[j])
    raw,terms=m.repeat(patch,rows,a,sign,coef)
    baseline,direct=literal(patch,rows,a,coef)
    np.testing.assert_allclose(raw,direct,atol=2.e-9)
    growth=m.cross(rows,a[:5],sign)
    co=m.masks(m.sources(baseline,growth,sign))
    projected=m.masks(terms)
    for j in [0,8,15]:
        for k,q in enumerate([-1,1]):
            keep=sign[:,j]==q
            ids=np.cumsum(keep)-1
            retain=np.r_[keep[a[:5,8].astype(int)],[True]*3]
            v=rows[keep].copy()
            v[:,4]*=2.
            x=a[retain].copy()
            real=np.flatnonzero(retain[:5])
            for i,original in enumerate(real):
                x[i,8]=ids[int(x[i,8])]
                x[i,9:]=2.*(random[original]+optical(v,a[original]))
                x[i,6]*=2.
            measured,target=literal(patch,v,x,coef[retain])
            # A retained template carries weight two, canceled by the correction factor 1/2.
            np.testing.assert_allclose(projected[:,:,k,j],target,atol=2.e-9)
            np.testing.assert_allclose(co[keep,:,k,j],measured,atol=2.e-9)
            np.testing.assert_allclose(co[~keep,:,k,j],0.,atol=2.e-10)


def test_validation():
    patch,rows,a,coef,sign=sample()
    with pytest.raises(ValueError):
        m.repeat(patch,rows,a,sign[:,1:],coef)
    with pytest.raises(ValueError):
        m.cross(rows,a,sign*0)
    with pytest.raises(ArithmeticError):
        m.cross(rows,a,sign)
    with pytest.raises(ArithmeticError):
        m.repeat(patch,rows[::-1],a,sign,coef)
