"""X2e. What survives projecting the observed ACT realization out of Planck?"""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from .planck_window import OUT,ORDER,ORDERS,MAPS,grid,read,matched,load,adjoint,WORKERS
from .planck_power import spectrum
from .planck_gaussian import window_powers,P

BANDS=['long','330','400','480','low','middle']


def kernel(a):
    h=[]
    for sample,b,x,where in matched(a):
        for u in x.T:
            k=u!=0
            h.append(adjoint(u[k],where[k],threads=WORKERS))
    return window_powers(h)


def contract(K,S):
    return np.einsum('lij,l->ij',K,S)


def residual(V,U,C):
    """Regression of Y on X. V=Var(Y), U=Var(X), C=Cov(Y,X)."""
    R=np.linalg.solve(U,C.T).T
    W=V-R@C.T
    if np.linalg.eigvalsh(W).min()<-1.e-12*np.diag(V).max():
        raise ValueError('Negative residual variance')
    return R,(W+W.T)*.5


def pool(V,j):
    u=np.zeros(P)
    u[j::len(ORDERS)]=1./np.diag(V)[j::len(ORDERS)]
    return u/u.sum()


def diagnostics(e,a,U):
    uncentered=e.T@e
    se=np.sqrt(np.diag(uncentered))
    corr=np.sum(e*a,axis=0)/(se*np.linalg.norm(a,axis=0))
    vs=np.sqrt(np.diag(U))
    return e.sum(axis=0),vs,se,corr


def innovations(power,K,pr4,act,t):
    """Scalar, vector and mode-wise residuals, using fixed (fitted) theoretical covariances."""
    pp,cross,aa=power[:,0,0],power[:,0,1],power[:,1,1]
    p=pr4@t
    a=act@t
    V=contract(K,t*t*pp)
    U=contract(K,t*t*aa)
    C=contract(K,t*t*cross)
    G=np.diag(C)/np.diag(U)
    B=np.diag(G)
    W=V-B@C.T-C@B+B@U@B
    results=[('scalar',p-a@B,W,G)]
    R,Q=residual(V,U,C)
    results.append(('full',p-a@R.T,Q,np.diag(R)))
    g=cross/aa
    H=contract(K,t*t*(pp-cross*g))
    results.append(('spectral',p-act@(t*g),H,np.full(len(Q),np.nan)))
    for kind,e,h,slope in results:
        y,vs,se,corr=diagnostics(e,a,h)
        for i,(sample,order) in enumerate(ORDER):
            yield dict(sample=sample,ordering=order,method=kind,planck=p[:,i].sum(),act=a[:,i].sum(),
                regression=slope[i],gain=slope[i]*np.sqrt(U[i,i]/V[i,i]),
                value=y[i],se=vs[i],t=y[i]/vs[i],regional=se[i],empirical_corr=corr[i])


def condition(power,K,pr4,act,t,t0,other):
    pp,cross,aa=power[:,0,0],power[:,0,1],power[:,1,1]
    gap=(pr4-act)@t
    a=act@t0
    obs=gap.sum(axis=0)
    seen=a.sum(axis=0)
    V=contract(K,t*t*(pp+aa-2.*cross))
    U=contract(K,t0*t0*aa)
    C=contract(K,t*t0*(cross-aa))
    R,W=residual(V,U,C)
    proj={'zero':np.zeros(P),'half_observed':seen*.5,'observed':seen,'outside':other}
    for name,mu in proj.items():
        h=R@(seen-mu)
        r=obs-h
        q=r@np.linalg.solve(W,r)
        sigma=np.sqrt(np.diag(W))
        common=dict(scenario=name,Q=q,p_q=chi2.sf(q,len(W)))
        for i,(sample,order) in enumerate(ORDER):
            yield dict(**common,sample=sample,ordering=order,gap=obs[i],expected=h[i],residual=r[i],
                conditional=sigma[i],t=r[i]/sigma[i],marginal=np.sqrt(V[i,i]),
                correlation=C[i,i]/np.sqrt(U[i,i]*V[i,i]))
        for j,order in enumerate(ORDERS):
            w=pool(V,j)
            s=np.sqrt(w@W@w)
            yield dict(**common,sample='pooled',ordering=order,gap=w@obs,expected=w@h,residual=w@r,
                conditional=s,t=w@r/s,marginal=np.sqrt(w@V@w),
                correlation=(w@C@w)/np.sqrt((w@U@w)*(w@V@w)))


def run():
    b,raw=read()
    optical,_=load()
    K=kernel(optical)
    power,scale=spectrum(b)
    outside=pd.read_csv(OUT/'pr4_primary.csv').query('area=="distant"').set_index(['sample','ordering'])
    g=grid()
    one=[]
    two=[]
    for j,p in enumerate(MAPS):
        subset=power[:,j*2:j*2+2,j*2:j*2+2]
        h='value' if p=='MV' else p+'_long'
        mu=outside.loc[ORDER,h].values
        for k in BANDS:
            args=subset,K,raw[:,:,j*2],raw[:,:,j*2+1],g[k]
            one.extend(dict(field=p,band=k,**row) for row in innovations(*args))
            two.extend(dict(field=p,band=k,**row) for row in condition(*args,g['long'],mu))
    a=pd.DataFrame(one)
    u=pd.DataFrame(two)
    print(a.query('field=="MV" & band=="long" & sample=="main"').round(5).to_string(index=False))
    print(u[u.band.isin(['long','330','400'])].query('field=="MV" & sample=="pooled" & ordering=="M"')
          .round(6).to_string(index=False))
    a.to_csv(OUT/'pr4_innovation.csv',index=False,float_format='%.12g')
    u.to_csv(OUT/'pr4_conditional.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
