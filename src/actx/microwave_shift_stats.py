"""Z51. Geographic slope curves and simultaneous bands for a common displacement."""
import numpy as np
from . import microwave_shift as a

s=a.s
AREAS=['B_miss','B_hit','A_miss','A_hit','all_miss','all_hit','B_all','all']
AXES=['west','north','both']
PICK=np.array([10,12,15])
NBOOT=9999


def include(group,name):
    _,x,y,hit=group.T
    b=(x!=1)&(y!=1)
    choices=dict(B_miss=b&(hit==0),B_hit=b&(hit==1),A_miss=~b&(hit==0),
                 A_hit=~b&(hit==1),all_miss=hit==0,all_hit=hit==1,B_all=b,
                 all=np.ones(len(b),bool))
    return choices[name]


def spatial(d,sel,component='parallel'):
    """Sum within each residue along each axis and form the two overlap contrasts."""
    group=d['group'][sel]
    n=d['n'][sel]
    z=d['total'][sel]
    codes,j=np.unique(group[:,0],return_inverse=True)
    shape=(len(codes),2)
    terms={'parallel':[(1,1.),(2,1.)],'perp':[(2,1.),(1,-1.)],
           'level':[(0,1.),(0,1.)]}[component]
    dens,nums=[],[]
    for axis,(k,sign) in enumerate(terms):
        label=group[:,axis+1]
        use=label!=1
        pair=j[use],label[use]//2
        count=np.zeros(shape)
        sums=np.zeros(shape+z.shape[1:-1])
        np.add.at(count,pair,n[use])
        np.add.at(sums,pair,sign*z[use,...,k])
        both=np.maximum(1.,count.sum(axis=1))
        coeff=(count[:,::-1]/both[:,None]).reshape(shape+(1,)*(sums.ndim-2))
        weighted=coeff*sums
        num=weighted[:,0]-weighted[:,1] if component!='level' else .5*(weighted[:,0]+weighted[:,1])
        dens.append(count.prod(axis=1)/both)
        nums.append(num)
    w=np.column_stack(dens)
    valid=(w>0.).any(axis=1)
    f=np.stack(nums,axis=1)
    return codes[valid],w[valid],f[valid]


def axes(v):
    return np.concatenate([v,v.mean(axis=1,keepdims=True)],axis=1)


def estimates(w,f):
    if len(w)<4 or np.any(w.sum(axis=0)-w<=0.):
        raise ValueError('axis support')
    den=np.concatenate([w.sum(axis=0,keepdims=True),w.sum(axis=0)-w])
    num=np.concatenate([f.sum(axis=0,keepdims=True),f.sum(axis=0)-f])
    theta=axes(num/den.reshape(den.shape+(1,)*(num.ndim-2)))
    err=theta[1:].std(axis=0)*np.sqrt(len(w)-1.)
    return theta[0],err,theta[1:]


def bootstrap(w,f,seed):
    n=len(w)
    z=f.reshape(n,-1)
    rng=np.random.default_rng(seed)
    store=np.empty((NBOOT,3,*f.shape[2:]))
    for j in range(0,NBOOT,400):
        q=rng.multinomial(n,np.full(n,1./n),min(NBOOT-j,400))
        den=q@w
        if (den<=0.).any():
            raise ArithmeticError('bootstrap support')
        num=(q@z).reshape(len(q),*f.shape[1:])
        y=num/den.reshape(den.shape+(1,)*(num.ndim-2))
        store[j:j+len(q)]=axes(y)
    return store


def roots(f,grid=a.SHIFTS):
    """Piecewise linear crossing detector. Use only unique roots on the grid."""
    if len(grid)!=f.shape[-1] or not np.all(np.diff(grid)>0.):
        raise ValueError('shift grid')
    lo=f[...,:-1]
    hi=f[...,1:]
    use=(lo*hi)<0.
    exact=(f==0.)
    n=use.sum(axis=-1)+exact.sum(axis=-1)
    delta=np.divide(lo,lo-hi,out=np.zeros_like(lo,dtype=float),where=use)
    crossings=np.sum(np.where(use,grid[:-1]+delta*np.diff(grid),0.),axis=-1)
    point=np.where(n==1,crossings+np.sum(exact*grid,axis=-1),np.nan)
    return n,point


def simultaneous(point,se,draw,coverage=.975):
    """Bootstrap the maximum centered studentized deviation across all supplied elements."""
    if np.any(se<=0.) or draw.shape[1:]!=point.shape:
        raise ValueError('band support')
    residual=np.abs((draw-point)/se)
    sup=residual.reshape(len(draw),-1).max(axis=1)
    c=np.quantile(sup,coverage)
    return c,point-c*se,point+c*se


def interpolate(z,at,grid=a.SHIFTS):
    """One grid per row. Return NaN when the requested displacement is unsupported."""
    k=np.clip(np.searchsorted(grid,at)-1,0,len(grid)-2)
    v=(at-grid[k])/(grid[k+1]-grid[k])
    a=np.arange(len(z))
    value=z[a,k]*(1.-v)+z[a,k+1]*v
    return np.where((at>=grid[0])&(at<=grid[-1]),value,np.nan)
