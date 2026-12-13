"""Z14. Symmetries of an arbitrary fourth redshift in a quartet."""
from functools import lru_cache
import numpy as np
from scipy.special import eval_legendre
from . import quartet as q

D=q.CHART.T*(2./np.sqrt(3.))
ORDERS=(12,)+tuple(range(16,37,2))
MAIN=['T','smooth','T16','T18']


@lru_cache(maxsize=None)
def constants(degree):
    if degree<4 or degree%2:
        raise ValueError('degree')
    shared=eval_legendre(degree,1./np.sqrt(3.))
    diagonal=(1.+3.*eval_legendre(degree,1./3.))/4.
    axis=(1.+2.*eval_legendre(degree,0.))/3.
    return shared/diagonal,axis-shared**2/diagonal


def direction(v):
    x=(v-v[:,:1])@q.CHART.T
    r=np.linalg.norm(x,axis=1)
    if not (r>0.).all() or not np.isfinite(r).all():
        raise ValueError('no direction')
    return x/r[:,None]


def harmonics(x,maxdegree=36):
    """Legendre recurrence evaluated on three axes and four diagonal directions."""
    if x.ndim!=2 or x.shape[1]!=3 or maxdegree not in ORDERS:
        raise ValueError('input')
    np.testing.assert_allclose((x*x).sum(axis=1),1.,rtol=1.e-12,atol=1.e-12)
    u=np.c_[x,x@D.T].clip(-1.,1.)
    p,r=np.ones_like(u),u
    norm=0.
    smooth=np.zeros(len(x))
    h={}
    for l in range(2,maxdegree+1):
        p,r=r,((2*l-1)*u*r-(l-1)*p)/l
        if l not in ORDERS:
            continue
        a,k=constants(l)
        y=r[:,:3].mean(axis=1)-a*r[:,3:].mean(axis=1)
        h['T' if l==12 else f'T{l}']=y/k
        w=(2*l+1)*np.exp(-l*(l+1)*.005)
        smooth+=y*w
        norm+=k*w
    h['smooth']=smooth/norm
    return h


def win(p):
    """Equal allocation of ties. Values of the winning score range from -1/2 to 1."""
    best=p>=p.max(axis=1)[:,None]-1.e-12
    return (3.*best/best.sum(axis=1)[:,None]-1.)*.5


def agreement(x,dist,cost):
    c=win(x*x)
    def average(t,atol=1.e-10):
        take=t<=t.min(axis=1)[:,None]+atol
        return (take*c).sum(axis=1)/take.sum(axis=1)
    return dict(C=average(cost),nearest=average(np.minimum(dist[:,:3],dist[:,3:])),
                worst=average(-cost))


def square(x):
    """Coordinates uniform on the unit square for isotropic directions modulo symmetry."""
    z,y,a=np.sort(np.abs(x),axis=1).T
    psi=np.arctan2(z,y)
    limit=np.cos(psi)/np.sqrt(1.+np.cos(psi)**2)
    az=(psi-np.arcsin(np.sin(psi)/np.sqrt(2.)))*(12./np.pi)
    height=(1.-a)/(1.-limit)
    s=np.column_stack([height,az])
    if not np.isfinite(s).all() or s.min()<-1.e-10 or s.max()>1.+1.e-10:
        raise ValueError('projection')
    return s.clip(0.,1.)


def features(v,points):
    x=direction(v)
    sky,dist,cost=q.geometry(points)
    h=harmonics(x)
    h.update(agreement(x,dist,cost))
    h['height'],h['az']=square(x).T
    return h
