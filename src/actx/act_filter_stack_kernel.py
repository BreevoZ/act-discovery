"""Z123. Conditional variance of signed stacks under spatially correlated weights."""
from functools import lru_cache
import numpy as np
from scipy.special import eval_legendre
import ducc0
from . import mark_window as w,act_filter_robust as q

e,a,f=q.e,q.a,q.f
MAXIMUM=1023
FIRST=32
BANDS=np.array([32,64,128,256,512])
BASE=(1.-e.TARGET)**2


@lru_cache(maxsize=4)
def multipoles(limit):
    ell,m=w.modes(limit)
    return ell,m*4.*np.pi/(2.*ell+1.)


def gram(where,y,limit=MAXIMUM,threads=3,accuracy=1.e-11):
    """Weighted aperture and filter amplitudes, columns A and V.

    Returns quadratic forms under unit-variance single degree fields.
    The last row is the diagonal covariance from independent unit marks.
    """
    if (where.shape!=(len(y),2) or y.ndim!=2 or y.shape[1]!=2 or
            not np.isfinite(y).all() or not np.isfinite(where).all() or limit<1):
        raise ValueError('spherical layout')
    ell,m=multipoles(limit)
    def transform(x):
        return ducc0.sht.adjoint_synthesis_general(map=np.ascontiguousarray(x[None,:],dtype=float),
              loc=where,lmax=limit,spin=0,nthreads=threads,epsilon=accuracy)[0]
    u,v=[transform(z) for z in y.T]
    def norm(x,z):
        return np.r_[np.bincount(ell,weights=m*(x[0].real*z[0].real+x[0].imag*z[0].imag)),
                     x[1]@z[1]]
    X,Y=(u,y[:,0]),(v,y[:,1])
    out=np.stack([norm(X,X),norm(Y,Y),norm(X,Y)],axis=1)
    if (np.any(out[:,:2]<0.) or not np.isfinite(out).all()
            or np.any(out[:,2]**2>out[:,0]*out[:,1]+1.e-10*np.max(abs(out))**2)):
        raise ArithmeticError('invalid covariance')
    np.testing.assert_allclose(out[0,:2],np.sum(y,axis=0)**2,rtol=1.e-7,
                               atol=1.e-8*np.max(out[-1,:2]))
    return out


def direct(where,y,degrees):
    th,phi=where.T
    x=np.column_stack([np.sin(th)*np.cos(phi),np.sin(th)*np.sin(phi),np.cos(th)])
    dot=x@x.T
    np.fill_diagonal(dot,1.)
    z=[]
    for k in degrees:
        c=y.T@eval_legendre(k,np.clip(dot,-1.,1.))@y
        z.append([c[0,0],c[1,1],c[0,1]])
    return np.asarray(z)


def bands(g):
    """First diagonal component, then top hats with constant C_l."""
    if g.shape!=(MAXIMUM+2,3):
        raise ValueError('multipoles')
    j=np.arange(MAXIMUM+1)
    mass=2*j+1
    b=[g[-1]]
    for low in BANDS:
        sl=slice(low,2*low)
        b.append(mass[sl]@g[sl]/mass[sl].sum())
    return np.asarray(b)


def ratio(g):
    if np.any(g[...,0]<=0.):
        raise ValueError('reference')
    return g[...,1]/g[...,0]/BASE


def white_floor(terms,noise):
    """Infimum independent fraction making every allowed mixture improve."""
    peak=np.max(terms[:,1]-BASE*terms[:,0])
    slack=BASE*noise[0]-noise[1]
    if slack<=0.:
        return np.nan
    return max(peak,0.)/(slack+max(peak,0.))


def widest(terms,first):
    """Longest contiguous band that fails, for constant C_l in the band.

    The first index is inclusive. Search for the longest nonnegative sum
    using decreasing record lows of the prefix sum and a reverse sweep.
    """
    z=(terms[:,1]-BASE*terms[:,0])*(2.*np.arange(first,first+len(terms))+1.)
    prefix=np.r_[0.,np.cumsum(z)]
    stack=[0]
    for i in range(1,len(prefix)):
        if prefix[i]<prefix[stack[-1]]:
            stack.append(i)
    lo,hi=0,0
    for j in range(len(terms),0,-1):
        while stack and prefix[j]>=prefix[stack[-1]]:
            k=stack.pop()
            if j-k>hi-lo:
                lo,hi=k,j
    return (hi-lo,lo+first,hi+first-1) if hi>lo else (0,-1,-1)


def summarize(g,first):
    t=g[first:-1]
    u=ratio(t)
    i=u.argmax()
    size,a0,a1=widest(t,first)
    return dict(first=first,maximum=u[i],degree=i+first,
         fail=(u>=1.).sum(),floor=white_floor(t,g[-1]),length=size,start=a0,stop=a1)


def audit():
    rows=[]
    rng=np.random.default_rng(123115)
    for j,n in enumerate([33,134,241]):
        loc=w.loc(rng.uniform(0.,360.,n),rng.uniform(-56.,-25.,n))
        y=rng.normal(size=(n,2))
        if j==1:
            y[:,1]=y[:,0]+1.e-4*y[:,1]
        if j==2:
            loc[::3]=loc[0].copy()
        degrees=np.array([0,1,2,7,31,32,127,512,1023])
        g=gram(loc,y)
        s=direct(loc,y,degrees)
        alt=gram(loc,y,threads=1,accuracy=2.e-12)
        error=np.max(abs(g[degrees]-s))/g[-1,:2].max()
        change=np.max(abs(g-alt))/g[-1,:2].max()
        if max(change,error)>5.e-9:
            raise ArithmeticError('Legendre audit')
        rows.append(dict(case=j,sites=n,comparison=len(s),error=error,alternate=change))
    return rows


if __name__=='__main__':
    rows=audit()
    print(rows)
    a.write('stack_audit',rows)
