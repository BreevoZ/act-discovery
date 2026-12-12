"""Ranked WH24 marks with separate intercept and local mass/redshift slopes per stratum."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .measure import sky_blocks
from .inference import holm
from .mark_pressure import APERTURES
from .sky_jack import covariance

PRIMARY=['cib4_contrast','baseline_main']


def observables(a,pressure,lens):
    out={}
    for key,x in pressure.items():
        out[key+'_contrast']=x[:,0]-x[:,2]
        out[key+'_ap']=x[:,3]-x[:,6]
    for key in ['cib4','y4','tsznull']:
        for j,col in enumerate(APERTURES):
            out[key+'_'+col]=pressure[key][:,j]
    for key,x in lens.items():
        if 'mask' not in key:
            out[key]=x
    for k in ['logM','z','source','S','r500','logN','bcg','zW1','w1mag','dec','richness']:
        out[k]=a[k].values
    return pd.DataFrame(out)


def design(a,mask,dz=.05,dm=.05,min_n=30,area=0,nuisance=(),score='S',top=False,continuous=False):
    """Freeze the empirically ranked optical sample, independent of ACT values."""
    i=np.flatnonzero(mask)
    z=(a.z.values[i]-.15)/dz
    m=a.logM.values[i]/dm
    l=np.floor(z+1.e-10).astype(int)
    h=np.floor(m+1.e-10).astype(int)
    labels=[a.spec.values[i],a.source.values[i],l,h]
    if area:
        labels.append(sky_blocks(a.ra.values[i],a.dec.values[i],area))
    _,s=np.unique(np.stack(labels,axis=1),axis=0,return_inverse=True)
    s=s.ravel()
    n=np.bincount(s)
    take=n[s]>=min_n
    keep=np.flatnonzero(take)
    k=i[keep]
    if not len(k):
        raise ValueError('Empty matched sample')
    _,g=np.unique(s[keep],return_inverse=True)
    g=g.ravel()
    rank=pd.Series(a[score].values[k]).groupby(g).rank(method='average').values
    pct=(rank-.5)/n[s[keep]]
    Z=np.sqrt(12.)*(pct-.5)
    if top:
        Z=np.where(pct>=.75,1.,np.where(pct<.25,0.,np.nan))
    if continuous:
        Z=a[score].values[k].copy()
    terms=[np.ones(len(i)),z-l-.5,m-h-.5]
    for v in nuisance:
        u=a[v].values[i]
        terms.append((u-u.mean())/u.std())
    X=np.stack(terms,axis=1)[keep]
    if top:
        ok=np.isfinite(Z)
        k,g,Z,X,pct=k[ok],g[ok],Z[ok],X[ok],pct[ok]
    return k,g,X,Z,pct


def sums(g,v,G=None):
    n=g.max()+1 if G is None else G
    x=v.reshape(len(v),-1)
    return np.array([np.bincount(g,weights=u,minlength=n) for u in x.T]).T.reshape((n,)+v.shape[1:])


def local_residual(g,X,V):
    """Separate WLS projections in each matching bin, using a pseudoinverse for ties."""
    gram=sums(g,X[:,:,None]*X[:,None,:])
    rhs=np.stack([sums(g,x[:,None]*V) for x in X.T],axis=1)
    fit=np.linalg.pinv(gram,rcond=1.e-11,hermitian=True)@rhs
    out=V.copy()
    for j,x in enumerate(X.T):
        out-=x[:,None]*fit[g,j,:]
    return out


def moments(g,X,Z,Y,blocks):
    """Partial slopes and area-clustered influence for a fixed optical design."""
    R=local_residual(g,X,np.column_stack([Z,Y]))
    z,y=R[:,0],R[:,1:]
    w=z/(z@z)
    slope=w@y
    np.testing.assert_allclose(w@Z,1.,rtol=1.e-9)
    np.testing.assert_allclose(w@X,0.,atol=2.e-9)
    # Inference for controls projected away is degenerate by construction.
    # Retain these balance diagnostics but do not assign p-values.
    np.testing.assert_allclose(slope,w@Y,rtol=1.e-8,atol=2.e-9)
    score=w[:,None]*(y-z[:,None]*slope)
    mean=Y.mean(axis=0)
    block,ix=np.unique(blocks,return_inverse=True)
    influence=sums(ix.ravel(),np.column_stack([score,(Y-mean)/len(Y)]))
    C=influence.T@influence*(len(block)/(len(block)-1.))
    return dict(slope=slope,mean=mean,cov=C,nblocks=len(block),w=w,score=influence,residual=z,
                cells=block,gain=z@z)


def refit(g,X,Z,Y,blocks,recompute_rank=False,ranks=None):
    """Exact deletion fits, preserving sample membership and optional re-ranking."""
    idx=np.unique(blocks)
    out=[]
    for b in idx:
        take=blocks!=b
        gg=g[take]
        u=Z[take]
        if recompute_rank:
            rank=pd.Series(ranks[take]).groupby(gg).rank(method='average').values
            u=np.sqrt(12.)*((rank-.5)/np.bincount(gg)[gg]-.5)
        z=local_residual(gg,X[take],u[:,None])[:,0]
        out.append((z@Y[take])/(z@z))
    return np.array(out)


def fieller(x,y,cov,crit):
    """Interval for x/y when the denominator is separated from zero."""
    c=crit**2
    a=y*y-c*cov[1,1]
    b=-2*(x*y-c*cov[0,1])
    d=x*x-c*cov[0,0]
    if a<=0 or b*b-4*a*d<0:
        return np.nan,np.nan
    return tuple((-b+np.array([-1.,1.])*np.sqrt(b*b-4*a*d))/(2*a))


def summarize(info,names,variant,n,num):
    dof=info['nblocks']-1
    q=t.ppf(.975,dof)
    rows=[]
    for j,name in enumerate(names):
        x=info['slope'][j]
        m=info['mean'][j]
        idx=[j,len(names)+j]
        C=info['cov'][np.ix_(idx,idx)]
        se,esm=np.sqrt(np.diag(C))
        frac=info['score'][:,j]**2
        ratio=x/m if abs(m)>1.e-12 else np.nan
        lo,hi=fieller(x,m,C,q)
        value=se>1.e-10
        rows.append(dict(variant=variant,quantity=name,n=n,strata=num,blocks=dof+1,
                         mean=m,mean_se=esm,estimate=x,se=se,lo=x-q*se,hi=x+q*se,
                         p=2*t.sf(abs(x/se),dof) if value else np.nan,fraction=ratio,
                         frac_lo=lo,frac_hi=hi,max_fraction=frac.max()/frac.sum() if value else np.nan))
    df=pd.DataFrame(rows)
    if variant=='primary':
        take=df.quantity.isin(PRIMARY)
        df.loc[take,'holm_2']=holm(df.p.values[take])
    return df


def run(a,obs,mask,tag,width=6.,offset=0.,**options):
    k,g,X,Z,pct=design(a,mask,**options)
    blocks=sky_blocks(a.ra.values[k],a.dec.values[k],width,offset)
    Y=obs.values[k].astype(float)
    if not np.isfinite(Y).all():
        raise ValueError('Nonfinite outcome')
    p=moments(g,X,Z,Y,blocks)
    df=summarize(p,list(obs),tag,len(k),len(np.unique(g)))
    return df,p,(k,g,X,Z,pct,blocks)
