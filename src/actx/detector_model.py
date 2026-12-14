"""Z42. Attribute the signed angular comparison to individual ACT catalog rows."""
import numpy as np
from . import detector_extract as d, sweep_opposite as o

m,a,s=d.m,o.a,o.s
SHIFTS=list(m.OFFSETS)
DESIGNS=m.NAMES
AREAS=o.FOCUS
FOOTPRINT=['A','B','C','CB','D']
MASKS=['union','S_only','I_only','intersection']
MATRIX=np.array([[1.,0.,0.],[1.,0.,-1.],[1.,-1.,0.],[-1.,1.,1.]])
PARTS=['observed','predicted','residual']
PIECES=['net','real','random','mean']
WINDOWS=['near_minus_far','near','far']
FIELDS=a.b.FIELDS
I,J=SHIFTS.index(-4),SHIFTS.index(4)


def cells(z,prior,area,name):
    j=int(area=='west')
    fixed=int(name in ['C','CB','D'])
    use=m.select(prior,d.t.CAPS[j])[0]
    common=(z['n'][:,0,j,2]>=d.ex.c.MIN).all(axis=1)
    original=(z['n'][:,1,j,2]>=d.ex.c.MIN).all(axis=1)
    if np.any((np.isin(z['block'],use)&~common)|(common&~original)):
        raise ValueError('non-nested samples')
    if name in ['B','CB']:
        use=z['block'][common]
    elif name=='D':
        use=z['block'][original]
    elif name not in ['A','C']:
        raise ValueError(name)
    if area=='complement':
        if name!='A':
            raise ValueError('complement defined on A')
        use=np.setdiff1d(use,m.select(prior,'west')[0])
    k=np.searchsorted(z['block'],use)
    sel=np.isin(z['cell'],use)&(z['pairs'][:,fixed,j,0]>0)
    data={key:z[key][k,fixed,j] for key in ['q','h','n']}
    data.update({key:z[key][sel,fixed,j] for key in ['pairs','table']})
    data.update({key:z[key][sel] for key in ['cell','det','hit','clean']})
    data['block']=use
    return data


def sum_by(v,idx,n):
    out=np.zeros((n,)+v.shape[1:])
    np.add.at(out,idx,v)
    return out


def info(data,field):
    """Combine catalog rows crossing spatial boundaries after fixing global optics."""
    w=np.ones(len(data['det']),bool) if field=='matched' else data['clean']
    det,first,inv=np.unique(data['det'][w],return_index=True,return_inverse=True)
    return dict(det=det,inv=inv,where=w,hit=data['hit'][w][first],counts=np.bincount(inv),
            pairs=sum_by(data['pairs'][w],inv,len(det)).astype(int),
            cell=np.searchsorted(data['block'],data['cell'][w]))


def masks(r):
    # [..., three masks, seven angles] -> union and three disjoint categories.
    result=np.einsum('mf,...fu->...mu',MATRIX,r)
    np.testing.assert_allclose(result[...,0,:],result[...,1:,:].sum(axis=-2),atol=1.e-13)
    return result


def make(data,meta,metric='residual'):
    table=data['table'][meta['where']]
    baseline=table[...,0]
    if metric=='all':
        return baseline[...,None]
    b=table[...,1:].reshape(baseline.shape+(d.K,d.N))
    obs=baseline[...,None,None]*data['hit'][meta['where'],None,None]
    if metric=='observed':
        return obs
    if metric=='predicted':
        return b
    if metric!='residual':
        raise ValueError(metric)
    return obs-b


def vectors(u):
    """[cells or rows, design, 7, ...] to reference L and product separated by anchor."""
    return u[:,:,:3],u[:,:,3:5],u[:,:,5:7]


def rdivide(a,z):
    return a/z.reshape(z.shape+(1,)*(a.ndim-z.ndim))


def dot(h,l):
    return np.einsum('bwi,nbi...->nbw...',h,l,optimize=True)


def normalize(q,h):
    Z=q.sum(axis=0)
    if np.any(Z<=0.):
        raise ValueError('nonpositive reference')
    A=rdivide(h.sum(axis=0),Z)
    return Z,A


def components(raw,q,h):
    """Additive rows for the real and random terms and reference centering."""
    Z,A=normalize(q,h)
    l,real,rnd=vectors(raw)
    mean=-dot(A@d.t.al.TRACE,l)
    entries=np.stack([real+rnd+mean,real,rnd,mean],axis=2)
    return rdivide(entries,Z[None])


def uncertainty(raw,q,h):
    """Raw is summed over rows within each cell. Keep the response to each cell."""
    Z,A=normalize(q,h)
    l,real,rnd=vectors(raw)
    mean=-dot(A@d.t.al.TRACE,l)
    terms=rdivide(np.stack([real+rnd+mean,real,rnd,mean],axis=2),Z[None])
    y=terms.sum(axis=0)
    dA=rdivide(h-q[:,:,None,None]*A,Z[None])@d.t.al.TRACE
    corr=-np.einsum('nbwi,bi...->nbw...',dA,l.sum(axis=0),optimize=True)
    dz=q.reshape(q.shape+(1,)*(y.ndim-1))*y
    dz[:,:,0]-=corr
    dz[:,:,3]-=corr
    score=terms-rdivide(dz,Z[None])
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=2.e-12)
    np.testing.assert_allclose(terms[:,:,0],terms[:,:,1:].sum(axis=2),atol=1.e-13)
    return terms,score


def project(v):
    # [row, 3 designs, 4 components, 2 windows,...].
    return np.einsum('db,kw,nbhw...->ndhk...',m.DESIGN,m.v.ARR[[2,0,1]],v,optimize=True)


def detector(data,meta):
    raw=data['table'][meta['where']]
    rows=sum_by(raw,meta['inv'],len(meta['det']))
    z=project(components(rows,data['q'],data['h']))
    total=z[...,0]
    pred=z[...,1:].reshape(total.shape+(d.K,d.N))
    obs=total[...,None,None]*meta['hit'][:,None,None,None]
    return total,obs,pred


def summary(data,meta,metric='residual',all_parts=False):
    raw=make(data,meta,metric)
    cell=sum_by(raw,meta['cell'],len(data['q']))
    terms,score=uncertainty(cell,data['q'],data['h'])
    if not all_parts:
        def net(u):
            return np.einsum('db,nb...->nd...',m.DESIGN,u[:,:,0,0]-u[:,:,0,1],optimize=True)
        return net(terms),net(score)
    return project(terms),project(score)
