"""Joint moments and weak-denominator inference for a discontinuity weighted by a map."""
import numpy as np
from scipy.stats import t
from .pivotal import analyze
from .ratios import fieller
from .sky_jack import covariance


def ratio_info(a,y,u,keep,width=6.,offset=0.):
    # The mark and angular kernel must share the same targets.
    d=u[:,0]-u[:,1]
    return analyze(a,np.column_stack([d,y,d*y,u,u*y[:,None]]),keep,width,offset)


def rset(x,y,C,n,label):
    kind,l,r=fieller(x,y,C,n)
    return {label:x/y if y else np.nan,label+'_set':kind,label+'_lo':l,label+'_hi':r}


def evaluation(v):
    A,M,N,I,O,Yi,Yo=v['avg']
    B=v['blocks']
    H=N-A*M
    U=v['cov']
    C=U[:3,:3]
    Hmat=np.array([[-M,-A,1.],[1.,0.,0.]])
    V=Hmat@C@Hmat.T
    r=rset(N,A,C[np.ix_([2,0],[2,0])],B,'marginal')
    change=rset(H,A,V,B,'change')
    s=np.sqrt(V[0,0])
    p=2*t.sf(abs(H/s),B-1) if s else np.nan
    u=v['score'][:,:3]@Hmat[0]
    z=(u*u)/(u@u) if u@u>0. else np.full(len(u),np.nan)
    return dict(n=v['n'],blocks=B,inside=I,outside=O,mark_in=Yi,mark_out=Yo,
                denominator=A,den_se=np.sqrt(C[0,0]),average=M,average_se=np.sqrt(C[1,1]),
                numerator=N,num_se=np.sqrt(C[2,2]),centered=H,se=s,t=H/s if s else np.nan,
                p=p,max_var=z.max(),effective=1./(z@z),**r,**change)


def contrasts(q):
    A,M,N=q.T[:3]
    return np.column_stack([A,M,N,N-A*M,N/A,N/A-M])


def resample(v,draws=19999,seed=18427):
    n=v['blocks']
    count=v['count']
    totals=np.column_stack([v['score'][:,:3]*v['n']+count[:,None]*v['avg'][:3],count])
    rng=np.random.default_rng(seed)
    reweight=rng.multinomial(n,np.full(n,1./n),draws)
    L=totals.sum(axis=0)-totals
    R=reweight@totals
    a=contrasts(v['avg'][None,:3])[0]
    d=contrasts(L[:,:3]/L[:,3,None])
    r=contrasts(R[:,:3]/R[:,3,None])
    V=covariance(np.vstack([a,d]))
    p=2*t.sf(abs(a[3])/np.sqrt(V[3,3]),n-1)
    return dict(delete_min=d[:,-1].min(),delete_max=d[:,-1].max(),
                delete_den_min=d[:,0].min(),jack_se=np.sqrt(V[3,3]),jack_p=p,
                boot_p_nonpositive=(r[:,0]<=0).mean(),
                boot_lo=np.quantile(r[:,-1],.025),boot_hi=np.quantile(r[:,-1],.975))
