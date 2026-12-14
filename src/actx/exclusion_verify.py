"""Standalone NumPy verifier of minimum cardinality on the native ACT grid.

Inputs are center codes, marked pixels, and the two original boolean masks.
No use of fitted candidate lists, private pixel claims or an optimizer.
"""
import numpy as np
from . import exclusion_decode as d

PROOF=d.PATH.with_name('exclusion_proof.npy')


def widths(n):
    """Tabulate the horizontal spans of a disk by chord distances."""
    dy=np.arange(1-n,n)
    dx=np.arange(0,3*n+1)
    lat=(np.arange(d.NY)-7560.)*d.STEP
    sinx=np.sin(dx*d.STEP)
    cosx=np.cos(dx*d.STEP)
    length=2.*np.sin(.99*n*d.STEP/2.)
    table=[]
    for shift in dy:
        other=lat+shift*d.STEP
        cs=np.cos(other)[:,None]
        sq=((cs*cosx-np.cos(lat)[:,None])**2+(cs*sinx)**2+
            (np.sin(other)-np.sin(lat))[:,None]**2)
        cover=sq<length**2
        width=cover.sum(axis=1)-1
        if np.any(cover[:,-1]) or not np.all(cover[:,0]) or np.any(cover[:,1:]&~cover[:,:-1]):
            raise ValueError('disk boundary')
        table.append(width)
    return np.stack(table,axis=1).astype(np.int32)


def overlaps(mark,table,shape):
    """By symmetry, a disk centered at a marked pixel visits its possible centers."""
    ny,nx=shape
    y,x=np.divmod(mark.astype(np.int64),nx)
    count=np.zeros(shape,np.uint16)
    h=table.shape[1]//2
    # Each marked pixel is distinct. Even a full box fits in the count type.
    if (1+2*int(table.max()))*table.shape[1]>=65535:
        raise ValueError('count range')
    for k in range(2*h+1):
        row=y+k-h
        w=table[y,k]
        keep=(row>=0)&(row<ny)
        dx=np.arange(-table[:,k].max(),table[:,k].max()+1)
        u,v=np.nonzero(keep[:,None]&(abs(dx)<=w[:,None]))
        np.add.at(count,(row[u],(x[u]+dx[v])%nx),1)
    return count


def conflicts(mask,count,table):
    """Find any site covering two markers and no good pixel, without erosion."""
    ny,nx=mask.shape
    h=table.shape[1]//2
    y,x=np.nonzero(mask&(count>=2))
    collisions=len(y)
    k=(y>=h)&(y<ny-h)
    y,x=y[k],x[k]
    # Early exits at both endpoints of every row. Any site that passes is
    # tested exhaustively against every required pixel.
    for col in [0,2*h,h]+[j for j in range(1,2*h) if j!=h]:
        if not len(y):
            break
        w=table[y,col]
        row=y+col-h
        k=mask[row,(x-w)%nx]&mask[row,(x+w)%nx]
        y,x=y[k],x[k]
    endpoints=len(y)
    for col in range(2*h+1):
        if not len(y):
            break
        width=table[y,col]
        dx=np.arange(-width.max(),width.max()+1)
        bad=~mask[y[:,None]+col-h,(x[:,None]+dx)%nx]
        keep=~np.any(bad&(abs(dx)<=width[:,None]),axis=1)
        y,x=y[keep],x[keep]
    return collisions,endpoints,len(y)


def verify(name,mask,codes,marks):
    """Return counts only after the upper and lower certificates agree."""
    radius,y,x=d.unpack(codes)
    if (marks.ndim!=1 or marks.shape!=codes.shape or marks.dtype!=np.dtype('<u4')
        or mask.dtype!=bool or mask.shape!=(d.NY,d.NX) or name not in ['S','I']):
        raise ValueError('geometry')
    which=(radius==3) if name=='S' else (radius!=3)
    mark=marks[which]
    if (np.any(mark>=d.STRIDE) or len(np.unique(mark))!=len(mark)
        or not mask.ravel()[mark].all()):
        raise ValueError('distinct marked failures')
    out=[]
    for size in ([3] if name=='S' else [6,10]):
        take=radius==size
        table=widths(size*2)
        count=overlaps(mark,table,mask.shape)
        if np.any(count[y[take],x[take]]!=1):
            raise ValueError('cover misses a marker')
        py,px=np.divmod(marks[take].astype(np.int64),d.NX)
        row=py-y[take]+size*2-1
        dx=(px-x[take]+d.NX//2)%d.NX-d.NX//2
        if np.any((row<0)|(row>=table.shape[1])) or np.any(abs(dx)>table[y[take],row]):
            raise ValueError('wrong pairing')
        pairs,edge,remaining=conflicts(mask,count,table)
        if remaining:
            raise ValueError('violated packing certificate')
        out.append(dict(mask=name,nominal=size,sites=take.sum(),markers=len(mark),
                  failed_collisions=pairs,after_endpoints=edge,legal_collisions=remaining))
        del count
    return out


def check(name,mask,centers=d.PATH,proof=PROOF):
    if not np.array_equal(d.decode(name,centers),mask):
        raise ValueError('inexact reconstruction')
    return verify(name,mask,np.load(centers,allow_pickle=False),np.load(proof,allow_pickle=False))
