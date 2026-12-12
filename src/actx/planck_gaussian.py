"""X2d. Model-based distribution of the entire nested-band search at fixed optical positions."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.special import gammaincc
from .planck_window import read,L,grid,matched,adjoint,OUT,ORDER,ORDERS,MAPS,load,WORKERS
from .planck_power import spectrum,D
from .mark_window import modes

P=len(ORDER)
R=len(MAPS)*P
DRAWS=49999
SEED=31929347


def window_powers(w,cap=L):
    """At every L, exact real Gram of arbitrary point windows, including cross-sample terms."""
    ell,mult=modes(cap)
    K=np.empty((cap+1,len(w),len(w)))
    for i,a in enumerate(w):
        for j in range(i+1):
            b=np.bincount(ell,weights=mult*(a.conj()*w[j]).real)
            K[:,i,j]=K[:,j,i]=b
    return K


def geometries(a,blocks,s):
    base=[]
    mod=[[] for _ in range(s.shape[1])]
    for key,b,w,where in matched(a):
        idx=np.searchsorted(blocks,b)
        np.testing.assert_equal(blocks[idx],b)
        for u in w.T:
            k=u!=0
            base.append(adjoint(u[k],where[k],threads=WORKERS))
            for z,t in zip(mod,s.T):
                z.append(adjoint(u[k]*t[idx[k]],where[k],threads=WORKERS))
    h=window_powers(base)
    return h,window_powers([a for z in mod for a in z])


def covariance(X,K):
    """Modes ordered by map then sample and optical contrast."""
    n=len(X)
    r=X.shape[1]
    p=K.shape[1]//r
    if X.shape!=(n,r,r) or K.shape!=(n,r*p,r*p):
        raise ValueError('Unmatched sky powers and windows')
    return (K.reshape(n,r,p,r,p)*X[:,:,None,:,None]).reshape(n,r*p,r*p)


def grouped(C,t):
    """Full covariance of all windows by exact contraction over multipoles."""
    n,r,_=C.shape
    V=(t[:,None,:]*t[None,:,:]).reshape(-1,n)@C.reshape(n,r*r)
    return V.reshape(len(t),len(t),r,r).transpose(0,2,1,3).reshape(len(t)*r,-1)


def factor(V):
    scale=np.sqrt(np.diag(V))
    W=V/np.outer(scale,scale)
    e,u=np.linalg.eigh((W+W.T)/2.)
    if e.min()<-1.e-9:
        raise ValueError('Joint covariance is indefinite')
    take=e>1.e-13
    A=u[:,take]*np.sqrt(e[take])
    np.testing.assert_allclose(A@A.T,W,atol=1.e-10)
    return A*scale[:,None]


def projections(x,a):
    """Yield the local null, scale and pooled tests for one field and window."""
    cov=a@a.T
    f=np.linalg.cholesky(cov)
    h=np.linalg.solve(f,a)
    np.testing.assert_allclose(h@h.T,np.eye(len(h)),atol=1.e-10)
    z=np.linalg.solve(f,x)
    yield dict(direction='joint',df=len(z),Q=z@z),h.T
    if len(x)==P:
        for j,key in enumerate(ORDERS):
            p=np.zeros(len(x))
            p[j::len(ORDERS)]=1./np.diag(cov)[j::len(ORDERS)]
            p/=p.sum()
            y=p@x
            s=np.sqrt(p@cov@p)
            yield dict(direction=key,df=1,Q=(y/s)**2,value=y,scale=s,t=y/s),(p@a/s)[:,None]


def tests(x,f,keys):
    info=[]
    sim=[]
    for j,p in enumerate(MAPS):
        parts={k:np.arange(R*i+j*P,R*i+(j+1)*P) for i,k in enumerate(keys)}
        parts['low+middle']=np.r_[parts['low'],parts['middle']]
        for k,ix in parts.items():
            for row,m in projections(x[ix],f[ix]):
                info.append(dict(field=p,band=k,**row))
                sim.append(m)
    return pd.DataFrame(info),np.column_stack(sim)


def trial(meta,W,draws=DRAWS):
    """Maximize a common tail probability scale, with the same residual field in all tests."""
    rng=np.random.default_rng(SEED)
    dims=meta.df.to_numpy()
    start=np.r_[0,dims.cumsum()[:-1]]
    prob=gammaincc(.5*dims,.5*meta.Q.to_numpy())
    null=[]
    for i in range(0,draws,1500):
        z=rng.normal(size=(min(draws-i,1500),len(W)))@W
        q=np.add.reduceat(z*z,start,axis=1)
        # Tail probability decreases in Q for each of the three dimensionalities.
        null.append(np.stack([gammaincc(k*.5,np.max(q[:,dims==k],axis=1)*.5)
                    for k in np.unique(dims)],axis=1).min(axis=1))
    adj=(1.+np.searchsorted(np.sort(np.concatenate(null)),prob,side='right'))/(draws+1.)
    return meta.assign(p=prob,p_scan=adj,draws=draws,seed=SEED,rank=len(W))


def compare(noise,obs,V,keys):
    # Compare both model and uncentered regional standard errors, with distinct weight choices.
    ref=pd.read_csv(OUT/'pr4_scan_local.csv').set_index(['field','band','sample','ordering'])
    val=[]
    for j,p in enumerate(MAPS):
        for l,k in enumerate(keys):
            for i,(sample,ordering) in enumerate(ORDER):
                ind=l*R+j*P+i
                m=obs[ind]
                q=ref.loc[(p,k,sample,ordering)]
                s=np.sqrt(V[ind,ind])
                np.testing.assert_allclose(q.value,m,atol=1.e-12)
                val.append(dict(noise=noise,field=p,band=k,sample=sample,ordering=ordering,
                    value=m,model_se=s,regional=q.scale,ratio=s/q.scale,t=m/s))
    return pd.DataFrame(val)


def run():
    t=monotonic()
    b,meas=read()
    filters=grid()
    g=np.array(list(filters.values()))
    sky,scale=spectrum(b)
    a,_=load()
    K,Kmod=geometries(a,b,scale)
    del a,_
    print('windows',round(monotonic()-t,1),flush=True)
    spectra=D@sky@D.T
    x=meas.sum(axis=0).transpose(1,0,2)
    projected=((x[::2]-x[1::2]).reshape(R,-1)@g.T).T.ravel()
    out=[]
    local=[]
    for name,h in [('isotropic',np.tile(K,(1,3,3))),('modulated',Kmod)]:
        C=covariance(spectra,h)
        V=grouped(C,g)
        F=factor(V)
        s,weights=tests(projected,F,list(filters))
        print(name,'testing',weights.shape,round(monotonic()-t,1),flush=True)
        r=trial(s,weights)
        r['noise']=name
        out.append(r)
        print(r.nsmallest(3,'p').round(6).to_string(index=False),flush=True)
        local.append(compare(name,projected,V,list(filters)))
    pd.concat(out).to_csv(OUT/'pr4_scan_gaussian.csv',index=False,float_format='%.12g')
    pd.concat(local).to_csv(OUT/'pr4_gaussian_se.csv',index=False,float_format='%.12g')
    print('time',round(monotonic()-t,1),flush=True)


if __name__=='__main__':
    run()
