"""Common gain for two noisy, correlated vectors. Projective inversion includes infinity."""
import numpy as np
from scipy.linalg import eigvals,solve_triangular
from scipy.optimize import minimize_scalar
from scipy.stats import f,chi2

HALF=np.pi/2


def critical(p,n,level=.95):
    if not (0<level<1 and 1<=p<n):
        raise ValueError('Hotelling dimensions')
    return p*(n-1)/(n-p)*f.ppf(level,p,n-p)


def tail(q,p,n):
    if not 1<=p<n:
        raise ValueError('Hotelling dimensions')
    return f.sf(q*(n-p)/(p*(n-1)),p,n-p)


def covariance(score):
    n=len(score)
    a=score.reshape(n,-1)
    if n<2 or not np.isfinite(a).all():
        raise ValueError('regional scores')
    return a.T@a*n/(n-1)


def zero(value,cov,n):
    p=len(value)
    if cov.shape!=(p,p) or not np.isfinite(cov).all():
        raise ValueError('covariance')
    np.linalg.cholesky(cov)
    q=value@np.linalg.solve(cov,value)
    return dict(q=q,p=tail(q,p,n),p_chi=chi2.sf(q,p),dimension=p,
                cond=np.linalg.cond(cov),regions=n)


def form(x,v):
    return np.sum(x*np.linalg.solve(v,x[...,None])[...,0],axis=-1)


def roots(a,b,c):
    """Real roots of det(A + Bt + Ct²) on [-1,1] using a companion pencil."""
    n=len(a)
    eye=np.eye(n)
    empty=np.zeros_like(eye)
    left=np.block([[empty,eye],[-a,-b]])
    right=np.block([[eye,empty],[empty,c]])
    z=eigvals(left,right)
    good=np.isfinite(z)&(np.abs(z.real)<=1.+1.e-8)&(abs(z.imag)<1.e-7)
    return np.clip(z.real[good],-1.,1.)


def ratio(a):
    if abs(abs(a)-HALF)<1.e-12:
        return np.copysign(np.inf,a)
    return np.tan(a)


class Profile:
    """Row-major ordering [numerator apertures, denominator apertures]."""
    def __init__(self,uv,cov):
        uv=np.asarray(uv,float)
        cov=np.asarray(cov,float)
        if (uv.ndim!=2 or uv.shape[0]!=2 or uv.size==0 or cov.shape!=(uv.size,uv.size)
                or not np.isfinite(uv).all() or not np.isfinite(cov).all()
                or not np.allclose(cov,cov.T,atol=1.e-16,rtol=1.e-10)):
            raise ValueError('profile dimensions or covariance')
        p=uv.shape[1]
        self.dim=p
        self.cond=np.linalg.cond(cov)
        np.linalg.cholesky(cov)
        # Identical nonsingular change of basis for both profiles and all covariances.
        w=solve_triangular(np.linalg.cholesky(cov[:p,:p]+cov[p:,p:]),np.eye(p),lower=True)
        v=np.kron(np.eye(2),w)
        a=v@cov@v.T
        self.A=a[:p,:p]
        self.B=-(a[:p,p:]+a[p:,:p])
        self.C=a[p:,p:]
        self.u,self.v=uv@w.T

    def distance(self,phi):
        x=np.cos(phi)[...,None]
        y=np.sin(phi)[...,None]
        m=x*self.u-y*self.v
        v=(x*x)[...,None]*self.A+(x*y)[...,None]*self.B+(y*y)[...,None]*self.C
        return form(m,v)

    def minimum(self,grid=256):
        if grid<8:
            raise ValueError('grid')
        h=np.pi/grid
        phase=h*np.arange(grid)
        q=self.distance(phase)
        if np.ptp(q)<1.e-13*max(1.,q.max()):
            return 0.,q[0]
        keep=(q<=np.roll(q,1))&(q<=np.roll(q,-1))
        opts=[]
        for k in np.where(keep)[0]:
            a=phase[k]
            answer=minimize_scalar(self.distance,bounds=(a-h,a+h),method='bounded',
                                   options={'xatol':1.e-13})
            if not answer.success:
                raise RuntimeError(answer.message)
            opts.append((answer.fun,answer.x))
        q,t=min(opts)
        t=(t+HALF)%np.pi-HALF
        return t,q

    def boundaries(self,limit):
        if not np.isfinite(limit) or limit<=0.:
            raise ValueError('critical value')
        # V - zz'/limit is positive semidefinite iff the projected statistic is admissible.
        a=self.A-np.outer(self.u,self.u)/limit
        b=self.B+(np.outer(self.u,self.v)+np.outer(self.v,self.u))/limit
        c=self.C-np.outer(self.v,self.v)/limit
        candidates=np.r_[np.arctan(roots(a,b,c)),np.arctan2(1.,roots(c,b,a))]
        angles=(candidates+HALF)%np.pi-HALF
        if len(angles):
            angles=np.sort(angles[np.abs(self.distance(angles)-limit)<1.e-7*(1.+limit)])
        return angles

    def sets(self,limit):
        """Closed angular components in the cut [-π/2,π/2], in radians."""
        roots1=self.boundaries(limit)
        angles=np.sort(np.r_[-HALF,roots1,HALF])
        points=angles[np.r_[True,np.diff(angles)>1.e-10]]
        points[-1]=HALF
        ok=self.distance((points[:-1]+points[1:])/2.)<=limit
        valid=self.distance(points)<=limit+2.e-10*(1.+limit)
        intervals=[]
        for j,x in enumerate(points):
            left=j>0 and ok[j-1]
            right=j<len(ok) and ok[j]
            if not left and right:
                low=x
            if left and not right:
                intervals.append((low,x))
            if not left and not right and valid[j]:
                intervals.append((x,x))
        return intervals

    def test(self,n,level=.95):
        t,q=self.minimum()
        p=self.dim
        limit=critical(p,n,level)
        intervals=self.sets(limit)
        if (abs(limit-q)>1.e-7*(1.+limit) and bool(intervals)!=(q<limit)):
            raise ArithmeticError('inconsistent minimum and set')
        # Verify the minimum against the independent matrix-pencil calculation.
        lower=q-1.e-6*(1.+q)
        if lower>0 and self.sets(lower):
            raise ArithmeticError('possible missed minimum')
        out=dict(q=q,p=tail(q,p,n),p_chi=chi2.sf(q,p),dimension=p,cond=self.cond,regions=n,
                 p_regular=chi2.sf(q,p-1) if p>1 else np.nan,
                 angle=np.rad2deg(t),gain=ratio(t),cut=limit,pieces=len(intervals),
                 any_gain=bool(intervals),infinity=self.distance(HALF)<=limit,
                 at_equal=self.distance(np.pi/4),p_equal=tail(self.distance(np.pi/4),p,n))
        return out,intervals
