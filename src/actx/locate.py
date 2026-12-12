"""Geographically clustered localization of a redshift-dependent discontinuity in a mark."""
import numpy as np
from scipy.optimize import minimize
from scipy.stats import t
from .measure import sky_blocks

PIVOT=.4
STEP=.1
POWER=np.arange(-9,55)/36.
LOGR=np.arange(-24,25)*.01-.4*2./3.
TRANSFORM=np.array([[1.,PIVOT/STEP],[0.,1./STEP]])


def model(t0=-PIVOT*2./3.,gamma=2./3.):
    return np.array([t0,STEP*gamma])


def window(u):
    return u*(u*u-3.)*np.exp(-.5*u*u)


def derivatives(x,h):
    """Columns are K, first and second derivatives with respect to the trial log radius."""
    u=x/h
    v=u*u
    a=np.exp(-.5*v)/h
    return np.stack([a*u*(v-3.),a*(v*(v-6.)+3.)/h,a*u*(v*(v-10.)+15.)/(h*h)],axis=-1)


def grid_stats(z,draws=3999,seed=37894):
    rng=np.random.default_rng(seed)
    maxi=[]
    for j in range(0,draws,512):
        g=rng.standard_normal((min(512,draws-j),z.shape[0]))
        maxi.extend((g@z).max(axis=1))
    return np.sort(maxi)


class Population:
    def __init__(self,group,mark):
        b,c=np.unique(group,return_inverse=True)
        self.labels=b
        self.index=c.ravel()
        self.n=len(self.index)
        self.B=len(b)
        self.count=np.bincount(self.index)
        self.mu=mark.mean()
        self.resid=mark-self.mu
        self.m=np.bincount(self.index,weights=self.resid)

    def moments(self,centered,plain):
        # Inputs are cell sums for the centered-mark and plain pair measurements.
        y=centered.sum(axis=0)/self.n
        x=plain.sum(axis=0)/self.n
        z=(centered-self.count[:,None]*y-self.m[:,None]*x)/self.n
        se=np.sqrt(self.B/(self.B-1)*np.sum(z**2,axis=0))
        return y,se,z

    def histogram(self,tag,values):
        return np.column_stack([np.bincount(tag,weights=x,minlength=self.B) for x in values.T])


class Fit:
    """Coordinate pair log(R), (log E - pivot)/step. Gradient in (log Rpivot, step*gamma)."""
    def __init__(self,population,i,logr,loge,w):
        self.pop=population
        self.tag=population.index[i]
        self.w=w
        self.weighted=w*population.resid[i]
        self.t=logr
        self.s=(loge-PIVOT)/STEP
        assert np.isfinite(logr+loge+w).all() and self.w.shape==self.t.shape==self.s.shape

    def grid(self,h=.04,dx=.0005,gamma=POWER,b=LOGR):
        # Quantize only for the search. The local fit uses the original pair coordinates.
        p=self.pop
        start=b.min()-8*h
        count=int(np.ceil((b.max()+8*h-start)/dx))+1
        kernel=window((start+dx*np.arange(count)[:,None]-b)/h)/h
        val=[]
        err=[]
        scores=[]
        for g in gamma:
            j=np.rint((self.t+self.s*(g*STEP)-start)/dx).astype(np.int64)
            k=(j>=0)&(j<count)
            ij=j[k]+count*self.tag[k]
            def bins(v):
                r=np.bincount(ij,v[k],minlength=p.B*count)
                return r.reshape((p.B,count))@kernel
            y,se,z=p.moments(bins(self.weighted),bins(self.w))
            val.append(y)
            err.append(se)
            scores.append(z)
        return np.ravel(val),np.ravel(err),np.column_stack(scores)

    def near(self,param,h=.04,span=.0):
        k=abs(self.t-param[0]+param[1]*self.s)<=9*h+span*(1.+abs(self.s))
        q=object.__new__(Fit)
        q.pop=self.pop
        for key in ['tag','w','weighted','t','s']:
            setattr(q,key,getattr(self,key)[k])
        return q

    def compute(self,param,h=.04):
        x=self.t-param[0]+param[1]*self.s
        q=derivatives(x,h)
        z=-self.s
        u=np.column_stack([q[:,0],q[:,1],q[:,1]*z,q[:,2],q[:,2]*z,q[:,2]*z*z])
        p=self.pop
        y,se,score=p.moments(p.histogram(self.tag,self.weighted[:,None]*u),p.histogram(self.tag,self.w[:,None]*u))
        return y,se,score

    def objective(self,param,h):
        u=(self.t-param[0]+param[1]*self.s)/h
        v=u*u
        exp=self.weighted*np.exp(-.5*v)/(h*self.pop.n)
        first=exp*(v*(v-6.)+3.)/h
        return -exp@(u*(v-3.)),np.array([-first.sum(),first@self.s])

    def optimum(self,seed,h=.04,span=.035):
        local=self.near(seed,h,span)
        opt=minimize(local.objective,seed,args=(h,),jac=True,method='L-BFGS-B',
                     bounds=np.column_stack([seed-span,seed+span]),options={'ftol':1.e-14,'gtol':1.e-9,'maxls':35})
        param=opt.x
        y,se,score=local.compute(param,h)
        H=y[np.array([[3,4],[4,5]])]
        B=self.pop.B
        negative=np.linalg.eigvalsh(H).max()<0.
        hit=(abs(param-seed)>.999*span).any()
        reliable=negative and not hit and np.max(abs(y[1:3]))<1.e-5
        # First-order influence of each geographic region on the location parameters.
        U=-score[:,1:3]@np.linalg.pinv(H).T
        V=B/(B-1.)*(U.T@U)
        C=TRANSFORM@V@TRANSFORM.T
        loga,gamma=TRANSFORM@param
        da,dg=np.sqrt(np.diag(C))
        t0=t.ppf(.975,B-1)
        # A nearly singular Hessian in no-signal trials gives no usable location range.
        top=loga+t0*da
        upper=np.exp(top) if top<np.log(np.finfo(float).max) else np.inf
        info=dict(h=h,peak=y[0],peak_se=se[0],peak_t=y[0]/se[0],b=param[0],b_se=np.sqrt(V[0,0]),
                  gamma=gamma,gamma_se=dg,gamma_lo=gamma-t0*dg,gamma_hi=gamma+t0*dg,
                  A=np.exp(loga),log_A_se=da,A_lo=np.exp(loga-t0*da),A_hi=upper,
                  correlation=C[0,1]/(da*dg),pivot_correlation=V[0,1]/np.sqrt(np.prod(np.diag(V))),
                  ok=reliable,hit_bound=hit,negative=negative,gradient=np.linalg.norm(y[1:3]),
                  max_linear_b=np.max(abs(U[:,0])),max_linear_gamma=np.max(abs(U[:,1]))/STEP,
                  blocks=B,targets=self.pop.n)
        return info,param,U

    def search(self,h=.04,draws=3999,**kwargs):
        y,se,z=self.grid(h,**kwargs)
        B=self.pop.B
        b,ex=np.meshgrid(LOGR,POWER)
        tval=y/se
        j=np.argmax(tval)
        upper=grid_stats(z*np.sqrt(B/(B-1.))/se,draws)
        crit=np.quantile(upper,.95,method='higher')
        result=dict(grid_peak=tval[j],grid_gamma=ex.ravel()[j],grid_b=b.ravel()[j],
                    critical=crit,grid_p=(1+(upper>=tval[j]).sum())/(1.+draws))
        seed=model(result['grid_b'],result['grid_gamma'])
        return result,dict(gamma=ex.ravel(),b=b.ravel(),estimate=y,se=se,t=tval,lower=y-crit*se),seed


def construct(a,p,eligible,pairs,w,loge,mark=None,offset=0.,width=6.):
    if mark is None:
        mark=a.S.values
    b=sky_blocks(a.ra.values[eligible],a.dec.values[eligible],width=width,offset=offset)
    pop=Population(b,mark[eligible])
    k=pairs&eligible[p['i']]&(w!=0.)
    j=p['i'][k]
    i=np.cumsum(eligible)[j]-1
    return Fit(pop,i,np.log(p['r'][k]),loge[j],w[k])
