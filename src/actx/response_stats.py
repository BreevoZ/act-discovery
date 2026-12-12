"""Stratified moments and held-sky risk for constrained optical predictions."""
from dataclasses import dataclass
import numpy as np
from .ratios import fieller


def add(g,v,n):
    out=np.zeros((n,)+v.shape[1:])
    np.add.at(out,g,v)
    return out


@dataclass
class Series:
    n: np.ndarray  # full estimate, then omit one geographic block at a time
    count: np.ndarray
    mean: np.ndarray
    cov: np.ndarray

    def around(self,other):
        """Mean cross-product on this sample after subtracting other sample's means."""
        v=self.mean-other.mean
        return self.cov+v.transpose(0,2,1)@(v*(self.count/self.n[:,None])[:,:,None])


class Groups:
    """Per-cell statistics, allowing arbitrary stratum intercepts as nuisance terms."""
    def __init__(self,values,block,stratum):
        if not np.isfinite(values).all():
            raise ValueError('Non-finite values')
        self.blocks,g=np.unique(block,return_inverse=True)
        self.strata,h=np.unique(stratum,return_inverse=True)
        b,a=len(self.blocks),len(self.strata)
        m=values.shape[1]
        # Global shifts cancel also in held-out comparisons. Improve precision for large means.
        v=(values-values.mean(axis=0)).astype(float)
        self.N=len(v)
        self.G=b
        self.count=np.bincount(g*a+h,minlength=b*a).reshape(b,a)
        self.total=add(g*a+h,v,b*a).reshape(b,a,m)
        self.quad=add(g,v[:,:,None]*v[:,None,:],b)
        center=self.total.sum(axis=0)/self.count.sum(axis=0)[:,None]
        u=v-center[h]
        z=add(g,u[:,:,None]*u[:,None,:],b)
        self.cov=z.sum(axis=0)/self.N
        self.scores=(z-self.count.sum(axis=1)[:,None,None]*self.cov)/self.N

    def series(self,keep=None):
        """All deletions share their ordering, even when the dropped block is not in keep."""
        if keep is None:
            keep=np.ones(self.G,bool)
        def dataset(x):
            active=x*keep.reshape((-1,)+(1,)*(x.ndim-1))
            total=active.sum(axis=0)
            return np.concatenate([total[None],total-active])
        c,t,q=map(dataset,(self.count,self.total,self.quad))
        if (c<=0).any():
            raise ValueError('At least one stratum has no support')
        u=t/c[:,:,None]
        n=c.sum(axis=1)
        cov=(q-t.transpose(0,2,1)@u)/n[:,None,None]
        return Series(n,c,u,cov)


def inverse(C):
    return np.linalg.solve(C,np.broadcast_to(np.eye(C.shape[-1]),C.shape))


def fits(cov):
    """Input order X, Y, A_x, A_q. Solve exactly in observed optical units."""
    C=cov[:,:-3,:-3]
    c=cov[:,:-3,-3]
    H=cov[:,:-3,-2:]
    inv=inverse(C)
    b=(inv@c[:,:,None])[:,:,0]
    fits={'free':b}
    for j,label in enumerate(['M','N','R','BCG'][:c.shape[1]]):
        q=np.zeros_like(c)
        q[:,j]=c[:,j]/C[:,j,j]
        fits[label]=q
    for key,h in [('x',H[:,:,:1]),('q',H[:,:,1:]),('both',H)]:
        u=inv@h
        r=h.transpose(0,2,1)
        coef=np.linalg.solve(r@u,r@b[:,:,None])
        fits[key]=b-(u@coef)[:,:,0]
    # Partial shrinkage removes a fixed fraction of each *signed* training moment.
    for alpha in [.25,.50,.75]:
        fits['partial'+str(int(100*alpha))]=b+alpha*(fits['both']-b)
    return fits


def moments(b,cov):
    """Per-optical-prediction variance, cross moments and risk difference."""
    a=(b[:,None,:]@cov[:,:-3,:])[:,0,:]
    v=(b*a[:,:-3]).sum(axis=1)
    return dict(variance=v,cov_y=a[:,-3],cov_x=a[:,-2],cov_q=a[:,-1],gain=2*a[:,-3]-v,
                baseline=cov[:,-3,-3])


def standardized(d,free):
    sd=np.sqrt(d['variance'])
    return {**d,'sd':sd,'risk_fraction':d['gain']/d['baseline'],
            'gain_diff':d['gain']-free['gain'],'fraction':d['gain']/free['gain'],
            'x':d['cov_x']/sd,'q':d['cov_q']/sd,'y':d['cov_y']/sd,
            'slope':d['cov_y']/d['variance']}


def jackcov(*variables):
    x=np.column_stack(variables)[1:]
    u=x-x.mean(axis=0)
    return (u.T@u)*((len(x)-1.)/len(x))


def summarize(v,free,b=None):
    """The geographic jackknife includes refitting both intercepts and slopes."""
    w=standardized(v,free)
    if b is not None:
        for j,name in enumerate(['M','N','R','BCG'][:b.shape[1]]):
            w['b_'+name]=b[:,j]
    out={}
    for k,u in w.items():
        out[k]=u[0]
        out[k+'_se']=np.sqrt(jackcov(u)[0,0])
    a,f=v['gain'],free['gain']
    label,l,r=fieller(a[0],f[0],jackcov(a,f),len(f)-1)
    out.update(fraction_set=label,fraction_lo=l,fraction_hi=r,
               min_leave_gain=a[1:].min(),max_leave_gain=a[1:].max())
    return out


def validation(stats,fold):
    # k indexes the test fold. The strata-only predictor uses training means.
    # Evaluation of signed cross moments subtracts test means within strata.
    groups=[stats.series(fold==j) for j in (0,1)]
    records={}
    coef={}
    for k in [0,1]:
        test,train=groups[k],groups[1-k]
        coef[k]=fits(train.cov)
        risk=test.around(train)
        v={}
        for name,b in coef[k].items():
            raw=moments(b,risk)
            d=moments(b,test.cov)
            d.update(gain=raw['gain'],baseline=raw['baseline'])
            v[name]=d
        records[k]=v
    both={}
    for name in coef[0]:
        s=groups[0].n
        t=groups[1].n
        both[name]={key:(s*records[0][name][key]+t*records[1][name][key])/(s+t)
                    for key in records[0][name]}
    return records,coef,both


def model_geometry(s):
    """Association of the two constraint vectors in the C^-1 metric."""
    inv=inverse(s.cov[:,:-3,:-3])
    H=s.cov[:,:-3,-2:]
    v=H.transpose(0,2,1)@inv@H
    x=np.sqrt(v[:,0,0])
    q=np.sqrt(v[:,1,1])
    cos=v[:,0,1]/(x*q)
    v0=s.cov[0,:-3,:-3]
    out=dict(condition=np.linalg.cond(v0))
    for val,key in [(x,'norm_x'),(q,'norm_q'),(cos,'cosine')]:
        out[key]=val[0]
        out[key+'_se']=np.sqrt(jackcov(val)[0,0])
    return out

