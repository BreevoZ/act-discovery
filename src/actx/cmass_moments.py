"""Z8. Cross-footprint linear projection and its clustered influence function."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cmass_grid as cg
from .ratios import fieller
from .conditional_checks import merge_blocks

PRIMARY='mv_low'
OTHER={'act':'external','external':'act'}
GEO=[(6.,0.)]+[(x,y) for x in [12.,18.,24.,36.] for y in [0.,x/2.]]
SCHEMES=['unit','published','change','exact']


def basis(variant):
    names=['plain'+str(k) if variant=='plain' else 'x'+str(k) for k in range(4)]
    return names[1:] if variant=='outer' else names


def matrix(foot,field,variant,view='paired'):
    """Linear transformation on both sides of the scatter matrix."""
    cols=cg.fields(foot)
    names=basis(variant)+[field]
    eye=np.eye(len(cols))
    v=eye[[cols.index(k) for k in names]].T
    w=eye[[cols.index(k+'_ctrl') for k in names]].T
    if view=='paired':
        return v
    if view=='control':
        return w
    if view=='center':
        return v+w
    raise ValueError('unknown sightline variable')


def mask(t,variant):
    return (t['coverage']>=(60. if variant=='tight' else 30.))&(t['n']>=300)


def grid_moments(t,foot,field,variant,view='paired'):
    a=matrix(foot,field,variant,view)
    use=mask(t,variant)
    return t['block'][use], t['n'][use].astype(float), a.T@t['scatter'][use]@a


def galaxy_moments(t,grid,foot,field,variant,view='paired'):
    ok=np.isin(t['block'],grid['block'][mask(grid,variant)])
    n=t['n'][ok]
    xp=t['exposure'][ok,1]
    if (xp<=0).any() or len(n)<3:
        raise ValueError('insufficient galaxy support')
    a=matrix(foot,field,variant,view)
    # First column of each group holds its denominator.
    u=np.stack([n,xp,n],axis=1)
    return t['block'][ok],np.concatenate([u[:,:,None],t['sums'][ok]@a],axis=2),t['active'][ok]


def solve(t):
    return np.linalg.solve(t[...,:-1,:-1],t[...,:-1,-1,None])[...,0]


def linearize(t):
    total=t.sum(axis=0)
    A=total[:-1,:-1]
    if np.linalg.eigvalsh(A).min()<=0 or np.linalg.cond(A)>1.e5:
        raise ValueError('singular calibration')
    beta=solve(total)
    db=t[:,:-1,-1]-t[:,:-1,:-1]@beta
    scores=np.linalg.solve(A,db.T).T
    refits=solve(total-t)
    np.testing.assert_allclose(scores.sum(axis=0),0.,atol=1.e-9)
    return beta,scores,refits


@dataclass
class Fit:
    block: np.ndarray
    n: np.ndarray
    scatter: np.ndarray
    beta: np.ndarray
    scores: np.ndarray
    refits: np.ndarray


def fit(t,foot,field=PRIMARY,variant='main',view='paired'):
    b,n,a=grid_moments(t,foot,field,variant,view)
    if len(b)<3 or len(np.unique(b))!=len(b):
        raise ValueError('calibration cells')
    return Fit(b,n,a,*linearize(a))


def grid_function(beta,u):
    """u consists of a count followed by a flattened joint scatter matrix."""
    p=beta.shape[-1]+1
    t=u[:,1:].reshape(-1,p,p)/u[:,0,None,None]
    yy=t[:,-1,-1]
    xx=np.einsum('bi,bij,bj->b',beta,t[:,:-1,:-1],beta)
    xy=np.einsum('bi,bi->b',beta,t[:,:-1,-1])
    gain=2.*xy-xx
    return dict(improvement=gain,relative=gain/yy,corr=xy/np.sqrt(xx*yy),
                slope=xy/xx,observed_var=yy,predicted_var=xx,covariance=xy)


def galaxy_function(beta,u):
    """Rows are draws or differential points. Preserve shared normalizations."""
    t=u.reshape(len(u),3,-1)
    s=t[:,:,1:]/t[:,:,0:1]
    obs=s[:,:,-1]
    pred=np.einsum('bi,bki->bk',beta,s[:,:,:-1])
    result={}
    for name,x in [('observed',obs),('forecast',pred),('remaining',obs-pred)]:
        result['unit_'+name]=x[:,0]
        result['published_'+name]=x[:,1]
        result['change_'+name]=x[:,1]-x[:,0]
        result['exact_'+name]=x[:,2]
    return result


@dataclass
class Estimate:
    block: np.ndarray
    trained: np.ndarray
    tested: np.ndarray
    names: list
    value: np.ndarray
    score: np.ndarray
    deleted: np.ndarray

    def subset(self,names):
        k=[self.names.index(n) for n in names]
        return Estimate(self.block,self.trained,self.tested,names,self.value[k],
                        self.score[:,k],self.deleted[:,k])


def joint(cal,block,u,func):
    """Differentiate the normal equations on training sky, moments on test sky."""
    if len(np.unique(block))!=len(block) or len(block)<3:
        raise ValueError('test cells')
    bb=np.union1d(cal.block,block)
    a=np.searchsorted(bb,cal.block)
    j=np.searchsorted(bb,block)
    beta=np.broadcast_to(cal.beta,(len(bb),len(cal.beta))).copy()
    hats=beta.copy()
    hats[a]=cal.refits
    change=np.zeros_like(beta)
    change[a]=cal.scores
    z=np.zeros((len(bb),u.shape[1]))
    z[j]=u
    total=z.sum(axis=0,keepdims=True)
    v=func(cal.beta[None],total)
    names=list(v)
    def pack(x):
        return np.column_stack([x[k] for k in names])
    # Chain rule for all nonlinear outputs, analytic first-order fit response.
    h=pack(func(beta+1j*1.e-20*change,total+1j*1.e-20*z)).imag/1.e-20
    d=pack(func(hats,total-z))
    if not np.isfinite(h).all() or not np.isfinite(d).all():
        raise ValueError('undefined derivative or delete-one estimate')
    np.testing.assert_allclose(h.sum(axis=0),0.,atol=1.e-10)
    return Estimate(bb,np.isin(bb,cal.block),np.isin(bb,block),names,pack(v)[0],h,d)


def validate(cal,b,n,t):
    return joint(cal,b,np.column_stack([n,t.reshape(len(t),-1)]),grid_function)


def apply(cal,b,moments):
    return joint(cal,b,moments.reshape(len(b),-1),galaxy_function)


def covariance(e,width=6.,offset=0.,role='both'):
    """Union scores. Use the smaller number of participating regions for t tails."""
    use={'both':e.trained|e.tested,'training':e.trained,'test':e.tested}[role]
    k=merge_blocks(e.block[use],width,offset)
    _,i=np.unique(k,return_inverse=True)
    s=np.zeros((i.max()+1,len(e.names)))
    np.add.at(s,i,e.score[use])
    m=len(s)
    q=[len(np.unique(k[g[use]])) for g in [e.trained,e.tested]]
    count=min(q) if role=='both' else m
    if count<3:
        raise ValueError('insufficient coverage')
    return s.T@s*(m/(m-1)),m,count-1


def describe(e,keys,geo=False):
    for width,offset in GEO if geo else GEO[:1]:
        for role in ('both','test'):
            targets=[i for i,k in enumerate(e.names) if (k.endswith('_observed'))==(role=='test')]
            if not targets:
                continue
            try:
                cov,n,df=covariance(e,width,offset,role)
            except ValueError:
                if width==6.:
                    raise
                continue
            for j in targets:
                v=e.value[j]
                err=np.sqrt(cov[j,j])
                z=v/err if err>0 else np.nan
                row=dict(**keys,quantity=e.names[j],width=width,offset=offset,regions=n,df=df,
                         value=v,se=err,t=z,p=2*student.sf(abs(z),df))
                if width==6.:
                    d=e.deleted[:,j]
                    if role=='test':
                        d=d[e.tested]
                    jk=d.std(ddof=0)*np.sqrt(len(d)-1)
                    row.update(delete_min=d.min(),delete_max=d.max(),jack_se=jk)
                yield row


def ratio(e,scheme='exact'):
    t=e.subset([scheme+'_forecast',scheme+'_observed'])
    v,regions,df=covariance(t)
    x,y=t.value
    kind,l,r=fieller(x,y,v,df+1)
    return dict(predicted=x,observed=y,ratio=x/y if y else np.nan,kind=kind,
                lo=l,hi=r,regions=regions,df=df,cov=v[0,1],var_x=v[0,0],var_y=v[1,1])
