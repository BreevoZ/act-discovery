"""Z50e. Ratio optima and shared-label witnesses for parallel contrasts."""
import numpy as np
from . import microwave_relabel as b


class Ratio:
    """A single signed interaction on one set of sky memberships."""

    def __init__(self,sky,label,blank,z):
        self.sky,self.label,self.blank,self.z=sky,label,blank,z
        self.zero=b.build(sky,label,blank,np.zeros_like(z),-1.)
        self.min_den,_,self.kill=b.optimize(self.zero)
        self.base=self.evaluate([])
        self.tol=1.e-11*max(1.,abs(self.base*self.min_den[0]))
        self.cache={}

    def evaluate(self,ids):
        y=self.blank.copy()
        y[np.asarray(ids,int)]=True
        num,den=b.direct(self.sky,self.label,y,self.z)
        if den<=0.:
            raise ValueError('lost support')
        return num/den

    def minimum(self,k):
        if k<0 or k>=self.kill or self.min_den[k]<=0.:
            raise ValueError('cannot guarantee identification')
        if k in self.cache:
            return self.cache[k]
        r=self.base
        for iteration in range(1,32):
            cells=b.build(self.sky,self.label,self.blank,self.z,r)
            objective,trace,_=b.optimize(cells,limit=k)
            ids=b.recover(cells,trace,k)
            f=objective[k]
            if f>self.tol:
                raise ArithmeticError('infeasible incumbent')
            val=self.evaluate(ids)
            if abs(f)<=self.tol:
                # Every allowed denominator is at least min_den[k].
                lower=r+(min(f,0.)-self.tol)/self.min_den[k]
                if val<lower-1.e-10:
                    raise ArithmeticError('unattained certificate')
                row=dict(estimate=val,lower=lower,steps=iteration,residual=f,
                         min_den=self.min_den[k],spent=len(ids))
                self.cache[k]=row
                return row
            if val>=r:
                raise ArithmeticError('no descent')
            r=val
        raise ArithmeticError('iteration guard')


class Moves:
    """Explicit changes to both sums from moving one candidate from H to M."""

    def __init__(self,r):
        label=r.label
        ids=np.flatnonzero(label>=0)
        code,j=np.unique(r.sky,return_inverse=True)
        def grouped(v):
            a=np.zeros((len(code),2))
            np.add.at(a,(j[ids],label[ids]),v[ids])
            return a
        self.z=r.z
        n=grouped(np.ones(len(label)))
        self.w=(n.min(axis=1)>=2.)*n.prod(axis=1)/np.maximum(n.sum(axis=1),1.)
        self.level=np.clip(label,0,1)
        self.sign=np.where(label<0,0.,1.-2.*label)
        self.j=j
        self.n=n
        self.div=np.maximum(n*(n-1.),1.)
        self.u=grouped(r.blank.astype(float))
        self.x=grouped(r.z*r.blank)
        self.total=grouped(r.z)
        self.allowed=label>=0

    def update(self,i):
        if self.allowed[i]:
            j=self.j[i],self.level[i]
            self.u[j]+=1.
            self.x[j]+=self.z[i]

    def values(self):
        n,u,s,div=self.n,self.u,self.total,self.div
        p=u*(n-u)/div
        d=(n*self.x-u*s)/div
        f=self.w@(d[:,0]*p[:,1]-p[:,0]*d[:,1])
        den=self.w@(p[:,0]*p[:,1])
        here=self.j,self.level
        there=self.j,1-self.level
        dp=((n-2.*u-1.)/div)[here]
        dd=(n[here]*self.z-s[here])/div[here]
        df=self.sign*self.w[self.j]*(dd*p[there]-dp*d[there])
        dw=self.allowed*self.w[self.j]*dp*p[there]
        if den<=0.:
            raise ArithmeticError('invalid support for moves')
        candidate=np.divide(f+df,den+dw,out=np.full(len(df),np.inf),where=den+dw>1.e-12)
        return f/den,candidate


def greedy(ratios,limit):
    """One legal sequence on common fields. It may be suboptimal."""
    busy=ratios[0].blank.copy()
    if any(not np.array_equal(x.blank,busy) for x in ratios):
        raise ValueError('common observed label')
    if limit>=min(r.kill for r in ratios):
        raise ValueError('budget too large')
    active=[Moves(r) for r in ratios]
    out=[]
    scores=[]
    for k in range(limit+1):
        current,trial=zip(*(q.values() for q in active))
        scores.append(current)
        if k>0:
            np.testing.assert_allclose(current,previous,rtol=1.e-11,atol=1.e-10)
        if k==limit:
            break
        t=np.array(trial)
        mean=t.mean(axis=0)
        mean[busy]=np.inf
        j=int(np.argmin(mean))
        if not np.isfinite(mean[j]) or mean[j]>=np.mean(current):
            break
        out.append(j)
        busy[j]=True
        previous=t[:,j]
        for q in active:
            q.update(j)
    return np.asarray(out,int),np.asarray(scores)
