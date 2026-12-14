"""Z122. A sitewise envelope for the ratio to a finite-pixel aperture."""
from dataclasses import dataclass
from math import comb, factorial, fsum
import numpy as np
from . import act_filter_band_kernel as b,act_filter as f

a=b.a
STAR=dict(zip(a.MAPS,[17000,17000,11000,4000],strict=True))
SEGMENTS={17000:3,11000:2,4000:1}
NODES=12
TARGET=.05
CAP=.0499  # finite program has explicit margin below the target
ROUND=1.e-9  # per pixel allowance in absolute peak units, empirically checked


def contrasts(x,slope):
    """Frame [A, h] with the coefficient index last."""
    if x.shape[-1]!=a.M or x.shape[:-1]!=slope.shape:
        raise ValueError('shape')
    ref=x[...,a.K+1]
    return np.stack([ref,x[...,0]+slope*x[...,1]-ref,*np.moveaxis(x[...,2:5],-1,0)],axis=-1)


@dataclass
class Sites:
    mask: np.ndarray
    obs: np.ndarray
    norms: np.ndarray


def pixels(ra,dec):
    _,_,r,area=a.layout(ra,dec)
    w,_,d,*_=a.kernels(r,area)
    full=contrasts(w.swapaxes(1,2),np.broadcast_to(d[:,1:2],r.shape)).swapaxes(1,2)
    check=full@a.basis(r)[:,:,[0,1,-1]]
    ref=np.zeros_like(check)
    ref[:,0,0]=1.
    ref[:,0,1]=d[:,1]
    np.testing.assert_allclose(check,ref,rtol=0.,atol=1.e-11)
    return r,full,d[:,1]


def geometry(data,area):
    """Include all qualifying 12 and 24 arcmin layouts, without sky values."""
    w,t,g,rec=data
    use=g&a.sample.sky(w,area)[:,None]
    row,slot=np.nonzero(use)
    ra,dec=a.z.directions(w)
    ra,dec=ra[row,slot+1],dec[row,slot+1]
    obs=np.empty((len(row),5,b.ORDER))
    norms=np.empty((len(row),5))
    slope=rec['slope'][use[g],1]
    for start in range(0,len(row),192):
        i=slice(start,start+192)
        r,k,d=pixels(ra[i],dec[i])
        np.testing.assert_allclose(d,slope[i],rtol=0.,atol=1.e-13)
        obs[i]=b.moments(k,r)
        norms[i]=abs(k).sum(axis=-1)
    return Sites(use[use.any(axis=1)],obs,norms)


def bound(limit,n=NODES,pieces=None):
    """Real-arithmetic per-pixel sup error, plus a separate numerical margin."""
    pieces=pieces or SEGMENTS[limit]
    r=a.CAP/a.SIGMA
    x=b.SIG*limit*1.1
    span=.3*b.SIG*limit/pieces
    # |G^(n)| <= x E (r+|Z|)^(n-1) + (n-1) E (r+|Z|)^(n-2).
    mom=[1.,np.sqrt(2./np.pi)]
    for j in range(2,n):
        mom.append((j-1)*mom[j-2])
    def envelope(k):
        return fsum(comb(k,j)*r**(k-j)*mom[j] for j in range(k+1))
    interp=(x*envelope(n-1)+(n-1)*envelope(n-2))*2*(span/4.)**n/factorial(n)
    # Chebyshev interpolation in r^2 is even interpolation on 2p radial nodes.
    p=2*b.ORDER
    radial=2.*(x*r/2.)**p/factorial(p)
    # Positive Gauss rule, compare both quadrature and integral to one Taylor polynomial.
    m=2*b.Q
    h=r+np.sqrt(m)
    quad=2*x*((h*x/2.)**m/factorial(m))*(x+m/h)
    # Absolute Lebesgue bounds follow from |T_i|<=1 and the DCT weights.
    exact=interp+(2*n-1)*(radial+(2*p-1)*quad)
    return dict(interp=interp,radial=radial,quad=quad,exact=exact,margin=ROUND,allowance=exact+ROUND)


def bern(x,n=NODES):
    x=np.atleast_1d(x)
    if np.any((x<0.)|(x>1.)) or not np.isfinite(x).all():
        raise ValueError('range')
    return np.column_stack([comb(n-1,k)*x**k*(1.-x)**(n-1-k) for k in range(n)])


def coeff(limit,n=NODES,pieces=None):
    """[radius degree, piece, Bernstein index] of the profile."""
    pieces=pieces or SEGMENTS[limit]
    z=.5*(1.+np.cos(np.pi*(np.arange(n)+.5)/n))
    edges=(.8+.3*(np.arange(pieces)[:,None]+z)/pieces)*limit
    q=b.representation(tuple((edge,0.) for edge in edges.ravel()))[:,::2]
    v=q.reshape(b.ORDER,pieces,n)
    return np.linalg.solve(bern(z,n),v.swapaxes(-2,-1)).swapaxes(-2,-1).copy()


def approximate(table,t):
    """Evaluate using normalized coordinates along the edge interval."""
    pieces=table.shape[1]
    t=np.atleast_1d(t)*pieces
    i=np.minimum(t.astype(int),pieces-1)
    return np.einsum('kij,ij->ki',table[:,i],bern(t-i,table.shape[-1]))


@dataclass
class Envelope:
    matrix: np.ndarray
    minimum: float
    error: np.ndarray

    def guard(self,c,maximum):
        """Conservative uniform fractional error including interpolation."""
        den=self.minimum-self.error[0]
        if den<=0. or np.any(np.asarray(maximum)<0.):
            raise ValueError('normalization')
        return maximum+(abs(c)@self.error[1:]+maximum*self.error[0])/den


def constraints(sites,limit):
    m=coeff(limit).reshape(b.ORDER,-1)
    response=(sites.obs@m).transpose(0,2,1).reshape(-1,5)
    ref=response[:,0]
    cover=sites.norms.max(axis=0)*bound(limit)['allowance']
    lower=ref.min()
    if lower<=cover[0] or not np.isfinite(response).all():
        raise ValueError('nonpositive Bernstein control value')
    return Envelope(np.ascontiguousarray(response[:,1:]/ref[:,None]),lower,cover)


def audit(limit):
    r=np.r_[np.linspace(0.,a.CAP,301),np.random.default_rng(122210).uniform(0.,a.CAP,121)]
    t=np.unique(np.r_[np.linspace(0.,1.,67),np.random.default_rng(122201).random(32)])
    limits=(.8+.3*t)*limit
    m=coeff(limit)
    grid=b.polys(r)@approximate(m,t)
    dense=np.column_stack([b.radial(r,k,n=129)[:,0] for k in limits])
    z=.5*(1.+np.cos(np.pi*(np.arange(NODES)+.5)/NODES))
    stats=bound(limit)
    alt=b.polys(r)@approximate(coeff(limit,n=10,pieces=5),t)
    direct=abs(dense-grid).max()
    repeat=abs(grid-alt).max()
    if max(direct,repeat)>ROUND/10.:
        raise ArithmeticError('insufficient numerical margin')
    return dict(limit=limit,n=NODES,pieces=SEGMENTS[limit],points=grid.size,
                condition=np.linalg.cond(bern(z)),direct=direct,repeat=repeat,**stats)


def run():
    rows=[audit(limit) for limit in SEGMENTS]
    for row in rows:
        print(row,flush=True)
    data=a.collect()
    geom=[]
    for area in f.AREAS:
        sites=geometry(data,area)
        v=f.panel(data,area,0)
        np.testing.assert_array_equal(sites.mask,v.test|v.fit)
        for limit in SEGMENTS:
            env=constraints(sites,limit)
            geom.append(dict(area=area,limit=limit,sites=len(sites.obs),rows=len(env.matrix),
                 reference=env.minimum,guard_unit=env.guard(np.ones(4),CAP),
                 **{f'l1_{i}':z for i,z in enumerate(sites.norms.max(axis=0))},
                 **{f'delta_{i}':z for i,z in enumerate(abs(env.matrix).max(axis=0))}))
            print(geom[-1],flush=True)
    a.write('envelope_checks',rows)
    a.write('envelope_geometry',geom)


if __name__=='__main__':
    run()
