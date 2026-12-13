"""Z13. All four-vertex angular cliques and orthogonal pair-split contrasts."""
import numpy as np
from scipy.spatial import cKDTree
from .geometry import ARCMIN
from .coherence import points, C

RMAX=2500.
INNER=1.5
OUTER=8.
RING=10.
EDGES=np.array([[0,1],[0,2],[0,3],[2,3],[1,3],[1,2]])
CHART=np.array([[1.,1.,-1.,-1.],[1.,-1.,1.,-1.],[1.,-1.,-1.,1.]])*.5


def sphere(table):
    if not table.id.is_unique or not (table.z>-1.).all():
        raise ValueError('ID or redshift')
    u=C*np.log1p(table.z.to_numpy(float))
    if not np.isfinite(u).all():
        raise ValueError('radial coordinate')
    return points(table.ra.values,table.dec.values),u


def means(v):
    # Shift before centering, including for four identical floating point values.
    x=v-v[:,:1]
    delta=x.mean(axis=1)
    return v[:,0]+delta,np.linalg.norm(x-delta[:,None],axis=1)


def edges(x,v,inner=INNER,outer=OUTER,limit=RMAX):
    """Build a sorted forward graph. A four-dimensional ball encloses the cuts."""
    chord=2.*np.sin(.5*outer*ARCMIN)
    radial=np.sqrt(2.)*limit
    if not (0<=inner<outer<=60. and limit>0. and
            x.shape==(len(v),3) and v.ndim==1 and len(v)<2**30):
        raise ValueError('invalid graph')
    sphere=np.c_[x/chord,v/radial]
    j=cKDTree(sphere).query_pairs(np.sqrt(2.)+1.e-9,output_type='ndarray')
    e=np.empty(len(j),bool)
    for start in range(0,len(j),250000):
        sl=slice(start,start+250000)
        a,b=j[sl].T
        d=np.linalg.norm(x[a]-x[b],axis=1)
        e[sl]=(d>=2*np.sin(.5*inner*ARCMIN))&(d<chord)&(np.abs(v[a]-v[b])<radial)
    return np.sort(j[e,0]*len(x)+j[e,1])


def grow(paths,n,graph):
    """Extend strictly increasing cliques. Only the last vertex's successors matter."""
    a,b=graph//n,graph%n
    offset=np.r_[0,np.bincount(a,minlength=n).cumsum()]
    size=np.diff(offset)[paths[:,-1]]
    if not size.sum():
        return np.empty((0,paths.shape[1]+1),np.int32)
    # No tail search past an allocated edge. n*n is larger than all encoded edges.
    lookup=np.r_[graph,n*n]
    parts=[]
    for begin in range(0,len(paths),30000):
        sl=slice(begin,begin+30000)
        s=size[sl]
        if s.sum()==0:
            continue
        p=paths[sl]
        y=np.repeat(np.arange(len(p)),s)
        pos=np.arange(len(y))+(offset[p[:,-1]]+s-s.cumsum())[y]
        extra=b[pos]
        for z in p.T[:-1]:
            code=z[y].astype(np.int64)*n+extra
            match=lookup[np.searchsorted(lookup,code)]==code
            y,extra=y[match],extra[match]
        if len(y):
            parts.append(np.c_[p[y],extra].astype(np.int32))
    return np.concatenate(parts) if parts else np.empty((0,paths.shape[1]+1),np.int32)


def cliques(x,v,bounds,inner=INNER,outer=OUTER,limit=RMAX):
    n=len(v)
    if n<4:
        return np.empty((0,4),np.int32)
    graph=edges(x,v,inner,outer,limit)
    pairs=np.c_[graph//n,graph%n].astype(np.int32)
    tri=grow(pairs,n,graph)
    q=grow(tri,n,graph)
    avg,r=means(v[q])
    lo,hi=bounds
    ok=(r>0.)&(r<limit)&(avg>=lo+limit)&(avg<=hi-limit)
    return q[ok]


def geometry(x):
    """Centroid, angular edges in matching order, and costs in squared chord arcmin."""
    if x.ndim!=3 or x.shape[1:]!=(4,3):
        raise ValueError('positions')
    y=x.mean(axis=1)
    y/=np.linalg.norm(y,axis=1)[:,None]
    d=np.column_stack([np.linalg.norm(x[:,a]-x[:,b],axis=1) for a,b in EDGES])
    cost=(d[:,:3]**2+d[:,3:]**2)/ARCMIN**2
    return y,2.*np.arcsin(.5*d)/ARCMIN,cost


def coordinates(x):
    return np.rad2deg(np.arctan2(x[:,1],x[:,0]))%360.,np.rad2deg(np.arcsin(x[:,2]))


def marks(v,cost):
    if (v.ndim!=2 or v.shape[1]!=4 or cost.shape!=(len(v),3)
            or not np.isfinite(cost).all() or not np.isfinite(v).all()):
        raise ValueError('matching')
    q=(v-v[:,:1])@CHART.T
    ss=np.sum(q*q,axis=1)
    if not (ss>0.).all():
        raise ValueError('zero spread')
    p=q*q/ss[:,None]
    close=cost<=cost.min(axis=1)[:,None]+1.e-10
    large=p>=p.max(axis=1)[:,None]-1.e-12
    choose=close/close.sum(axis=1)[:,None]
    rank=large/large.sum(axis=1)[:,None]
    a=(3.*p-1.)*.5
    # Conditional permutation variance, with averaging over tied cheapest matchings.
    var=np.mean(a*a,axis=1)*(3.*np.sum(choose*choose,axis=1)-1.)*.5
    h=np.sum(p*p,axis=1)
    p6=((231.*p-315.)*p+105.)*p-5.
    return dict(A=(choose*a).sum(axis=1),win=(choose*rank).sum(axis=1)-1./3.,
                H=h-.6,P6=np.mean(p6,axis=1)/16.,var=var,
                tied=close.sum(axis=1)>1,tied_speed=large.sum(axis=1)>1)


def weight(m):
    m=np.asarray(m,float)
    if not (m>=4).all():
        raise ValueError('quartet missing in local counts')
    return 6./((m-1.)*(m-2.)*(m-3.))


def environment(x,mean,ref,v,radius=RING,interval=RMAX,workers=4):
    """Counts at each centroid. The reference is the full sample before ACT cuts."""
    step=12000
    t=cKDTree(ref)
    out=np.zeros((len(x),2),np.int32)
    d=2.*np.sin(.5*radius*ARCMIN)
    for start in range(0,len(x),step):
        sl=slice(start,start+step)
        lists=t.query_ball_point(x[sl],d,workers=workers,return_sorted=True)
        n=np.fromiter(map(len,lists),int,count=len(lists))
        i=np.repeat(np.arange(len(n)),n)
        j=np.concatenate(lists).astype(np.int64)
        inside=np.linalg.norm(x[sl][i]-ref[j],axis=1)<d
        close=np.abs(mean[sl][i]-v[j])<interval
        out[sl,0]=np.bincount(i[inside],minlength=len(n))
        out[sl,1]=np.bincount(i[inside&close],minlength=len(n))
    return out
