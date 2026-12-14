"""Z50c. Marked interactions using signed approximate inverse blank probabilities."""
import numpy as np
from . import microwave_selection as q

h,s,m=q.h,q.s,q.m


def weights(empty,blank,n):
    """Product with the Fattorini reciprocal for N off-position trials."""
    if n<1 or np.any((blank<0)|(blank>n)) or np.any(blank!=np.floor(blank)):
        raise ValueError('blank count')
    return np.asarray(empty,dtype=float)*(n+1.)/(blank+1.)


def labels(counts,method):
    """All central and control apertures have the same solid angle."""
    vacant=counts==0
    if vacant.ndim!=2 or vacant.shape[1]!=9 or (counts<0).any():
        raise ValueError('aperture array')
    empty=vacant[:,0]
    blank=vacant[:,1:].sum(axis=1)
    if method in ('raw','pair'):
        return empty.astype(float)
    if method=='off':
        return vacant[:,1:].all(axis=1).astype(float)
    if method=='correct':
        return weights(empty,blank,8)
    if method=='pooled':
        return empty/vacant[:,1:].mean()
    if method=='even':
        return weights(empty,vacant[:,1::2].sum(axis=1),4)
    if method=='odd':
        return weights(empty,vacant[:,2::2].sum(axis=1),4)
    raise ValueError(method)


def factors(n,u,v,mx,hx,same,same_x,naive=False):
    """Return the signed mixed-pair probability, and each of its two marked totals."""
    if naive:
        den=np.maximum(n,1.)**2
        same=0.
        same_x=0.
    else:
        den=np.maximum(n*(n-1.),1.)
    a=(u*v-same)/den
    b=(mx*v[...,None]-same_x)/den[...,None]
    c=(hx*u[...,None]-same_x)/den[...,None]
    return a,b,c


def cross(n,p,miss,hit):
    """Contract two classes along the last count axis. Keep both conditional effects."""
    k=n.min(axis=-1)>=2.
    w=n.prod(axis=-1)/np.maximum(n.sum(axis=-1),1.)*k
    def marked(z):
        return w[...,None]*(z[...,0,:]*p[...,1,None]-z[...,1,:]*p[...,0,None])
    return w*p.prod(axis=-1),marked(miss),marked(hit),k


def four(label,j,size,blank,z,naive=False):
    """One row per field. Two within-class distinct pairs per signed quadruple."""
    sel=label>=0
    g=(j[sel],label[sel])
    u=blank[sel]
    v=1.-u
    t=z[sel]
    stacked=np.column_stack([np.ones(len(t)),u,v,u*v,u[:,None]*t,v[:,None]*t,(u*v)[:,None]*t])
    a=np.zeros((size,2,stacked.shape[1]))
    np.add.at(a,g,stacked)
    n,x,y,xy=np.moveaxis(a[:,:,:4],2,0)
    mx,hx,same=np.split(a[:,:,4:],3,axis=2)
    return cross(n,*factors(n,x,y,mx,hx,xy,same,naive))


def binary(label,j,size,blank,z):
    w,v,_,_=q.components(label,j,size,(blank==0.),z)
    return w,v[:,:,q.TERMS.index('miss_diff')],v[:,:,q.TERMS.index('hit_diff')],w>0.


def totals(block,parts,blank,method):
    code,j=np.unique(block,return_inverse=True)
    rows=[]
    for g,z in parts:
        if method=='raw':
            rows.append(binary(g,j,len(code),blank,z))
        else:
            rows.append(four(g,j,len(code),blank,z,method=='diagonal'))
    w,u,v,ok=[np.stack(x,axis=1) for x in zip(*rows)]
    active=ok.any(axis=1)
    return code[active],w[active],u[active],v[active]


def results(w,miss,hit,primary=None):
    den=w.sum(axis=0)
    if len(w)<3 or (den<=0.).any() or np.any(den-w<=0.):
        raise ValueError('four-field support')
    total=miss-hit
    x,se,loo=s.estimate(w,total)
    a,ase,_=s.estimate(w,miss)
    b,bse,_=s.estimate(w,hit)
    np.testing.assert_allclose(x,a-b,atol=1.e-10)
    if primary is not None:
        prob,interval=s.infer(w,total[:,:,primary:primary+1])
    rows=[]
    for i,value in enumerate(x):
        row=dict(value=value,se=se[i],miss=a[i],miss_se=ase[i],hit=b[i],hit_se=bse[i],
           min_delete=loo[:,i].min(),max_delete=loo[:,i].max())
        if i==primary:
            row.update(p=prob[0],lo95=interval[0,0],hi95=interval[1,0],
                       signs=s.SIGNS,draws=s.REPS)
        rows.append(row)
    return rows


def design(w):
    state=dict(blocks=len(w),valid=1)
    for j in range(w.shape[1]):
        x=w[:,j]
        tot=x.sum()
        active=(len(x)>2 and tot>0. and (tot-x>0.).all())
        if not active:
            state['valid']=0
        nums=dict(sum=tot,negative=(x<0.).sum(),support=(x!=0.).sum(),
                  effective=tot*tot/(x@x) if active else 0.,
                  min_den=np.min(tot-x) if len(x)>0 else 0.)
        state.update({k+str(j):v for k,v in nums.items()})
    return state
