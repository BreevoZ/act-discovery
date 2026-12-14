"""Z44. Invert the union of integer-centered spherical caps on a periodic CAR grid.

Classify every integer site by whole-disk containment. A site with a private
pixel is mandatory on any component for which an exact cover exists.
"""
from dataclasses import dataclass
import numpy as np
from scipy.ndimage import label
from .geometry import ARCMIN


@dataclass(frozen=True)
class Grid:
    ny:int
    nx:int
    equator:int
    step:float=.5*ARCMIN

    def __post_init__(self):
        if (self.nx>65535 or self.nx<128 or self.ny*self.nx>=2**31 or
            not (0<=self.equator<self.ny and self.step>0.) or
            max(self.equator,self.ny-1-self.equator)*self.step>1.24):
            raise ValueError('unsupported grid')

    def latitude(self,y):
        return (y-self.equator)*self.step


def disk(grid,r):
    """Row half-widths per center. r in pixel spacings, open spherical caps."""
    if not 1.<r<32.:
        raise ValueError('radius')
    n=int(np.ceil(r))-1
    dy=np.arange(-n,n+1)
    y=np.arange(grid.ny)[:,None]
    s=grid.step
    h=np.sin(.5*r*s)**2-np.sin(.5*dy*s)**2
    den=np.cos(grid.latitude(y))*np.cos(grid.latitude(y+dy))
    if den.min()<=0. or np.any(h<0.) or np.any(h>=den):
        raise ValueError('invalid latitude')
    bound=2.*np.arcsin(np.sqrt(h/den))/s
    # Exclude equality. Tolerance handles an integer root at the equator.
    span=(np.ceil(bound-1.e-10)-1.).astype(np.int32)
    if span.min()<0 or 2*span.max()+1>=grid.nx:
        raise ValueError('angular width')
    return span


def components(mask,ids):
    """Eight neighbors. Merge diagonal as well as horizontal seam links."""
    lab,n=label(mask,np.ones((3,3),bool))
    if n>=2**30:
        raise ValueError('labels')
    roots=np.arange(n+1,dtype=np.int32)
    def find(i):
        while roots[i]!=i:
            roots[i]=roots[roots[i]]
            i=roots[i]
        return i
    for y in np.flatnonzero(mask[:,0]):
        for t in range(max(y-1,0),min(y+2,len(mask))):
            if mask[t,-1]:
                a,c=find(lab[y,0]),find(lab[t,-1])
                roots[max(a,c)]=min(a,c)
    while not np.array_equal(roots,roots[roots]):
        roots=roots[roots]
    present,lookup=np.unique(roots[1:],return_inverse=True)
    code=lookup[lab.ravel()[ids]-1].astype(np.int32)
    return code,len(present),n


def bounding(y,x,code,n,nx):
    """Represent a seam crossing near x=0 with a negative left endpoint."""
    def edges(v):
        left=np.full(n,np.iinfo(np.int32).max,np.int32)
        right=np.full(n,np.iinfo(np.int32).min,np.int32)
        np.minimum.at(left,code,v)
        np.maximum.at(right,code,v)
        return left,right
    lo,hi=edges(x)
    wrapped=(hi-lo)>nx//2
    a=x-nx*(wrapped[code]&(x>=nx//2)).astype(np.int32)
    lo,hi=edges(a)
    y0,y1=edges(y)
    if ((hi-lo)>=nx//2).any():
        raise ValueError('large or ambiguous wrap')
    return np.column_stack([y0,y1,lo,hi,wrapped.astype(np.int32)])


def prefix(mask):
    ny,nx=mask.shape
    if nx>65535:
        raise ValueError('prefix overflow')
    p=np.zeros((ny,nx+1),np.uint16)
    np.cumsum(mask,axis=1,dtype=np.uint16,out=p[:,1:])
    return p


def sites(grid,y,x,p,width):
    """All contained cap centers as indices in the failed-pixel list."""
    h=width.shape[1]//2
    ok=(y>=h)&(y<grid.ny-h)
    k=np.flatnonzero(ok).astype(np.int32)
    # Quickly remove outside rows and thin necks.
    order=[h,-h,0]+[v for r in range(h-1,0,-1) for v in [r,-r]]
    for t in order:
        a=y[k]+t
        d=width[y[k],t+h]
        lo=x[k]-d
        hi=x[k]+d+1
        ns=p[a,hi%grid.nx].astype(np.int32)-p[a,lo%grid.nx]
        wrap=(lo<0)|(hi>=grid.nx)
        if wrap.any():
            ns[wrap]+=p[a[wrap],grid.nx]
        k=k[ns==2*d+1]
    return k


def incidence(grid,ids,y,x,width,which):
    """Exact sparse disk membership, one row per viable center."""
    chunks=[]
    edges=[0]
    h=width.shape[1]//2
    dy=np.arange(-h,h+1,dtype=np.int32)
    for start in range(0,len(which),5000):
        k=which[start:start+5000]
        w=width[y[k]]
        length=2*w+1
        count=np.sum(length,axis=1,dtype=np.int64)
        ends=np.cumsum(length,dtype=np.int64)
        n=ends[-1]
        if n>=2**30:
            raise ValueError('membership overflow')
        left=np.arange(n,dtype=np.int32)-np.repeat((ends-length.ravel()).astype(np.int32),length.ravel())
        yy=np.repeat((y[k,None]+dy).ravel(),length.ravel())
        xx=(left+np.repeat((x[k,None]-w).ravel(),length.ravel()))%grid.nx
        pix=yy*grid.nx+xx
        idx=np.searchsorted(ids,pix).astype(np.int32)
        np.testing.assert_array_equal(ids[idx],pix)
        chunks.append(idx)
        edges.extend((edges[-1]+np.cumsum(count)).tolist())
    return np.asarray(edges,np.int64),np.concatenate(chunks) if chunks else np.empty(0,np.int32)


def certificates(ind,idx,n):
    """Coverage, private pixels per site, and coverage by forced sites."""
    if ind[0]!=0 or ind[-1]!=len(idx) or (np.diff(ind)<=0).any():
        raise ValueError('empty disk')
    depth=np.bincount(idx,minlength=n)
    personal=np.add.reduceat((depth[idx]==1).astype(np.int32),ind[:-1],dtype=np.int64)
    cover=np.zeros(n,bool)
    cover[idx[np.repeat(personal>0,np.diff(ind))]]=True
    return depth,personal,cover


def invert(mask,grid,radii):
    if mask.shape!=(grid.ny,grid.nx) or mask.dtype!=bool or mask[[0,-1]].any():
        raise ValueError('mask bounds')
    ids=np.flatnonzero(mask).astype(np.int32)
    if not len(ids):
        raise ValueError('empty mask')
    y,x=np.divmod(ids,grid.nx)
    code,n,flat=components(mask,ids)
    bounds=bounding(y,x,code,n,grid.nx)
    p=prefix(mask)
    indexes=[]
    pixels=[]
    sizes=[]
    levels=[]
    for r in radii:
        span=disk(grid,r)
        k=sites(grid,y,x,p,span)
        ind,idx=incidence(grid,ids,y,x,span,k)
        indexes.append(k)
        pixels.append(idx)
        sizes.append(np.diff(ind))
        levels.append(np.full(len(k),r))
    del p
    k=np.concatenate(indexes)
    size=np.concatenate(sizes)
    pix=np.concatenate(pixels)
    ip=np.r_[0,np.cumsum(size)]
    if (code[pix]!=np.repeat(code[k],size)).any():
        raise ArithmeticError('disk crosses components')
    depth,private,cover=certificates(ip,pix,len(ids))
    counts=lambda a:np.bincount(code[a],minlength=n)
    def mask_area(w):
        # Integrate the full pixel in declination, converted to square arcmin.
        cs=np.cos(grid.latitude(y[w]))
        return np.bincount(code[w],weights=cs,minlength=n)*(2.*np.sin(.5*grid.step)*grid.step/ARCMIN**2)
    miss=counts(depth==0)
    unresolved=counts(~cover)
    cls=np.where(miss>0,2,np.where(unresolved>0,1,0))
    z=dict(bounds=bounds,plane=np.array(flat),count=counts(slice(None)),
         area=mask_area(slice(None)),missing=miss,needed=unresolved,
         degree=counts(k),forced=counts(k[private>0]),kind=cls,
         y=y[k],x=x[k],radius=np.concatenate(levels),component=code[k],
         pixels=size,private=private,depth=np.bincount(depth),
         uncovered=ids[depth==0])
    return z,(ids,code,ip,pix)


def intervals(grid,mask,bounds,ids,code,nominal):
    """Integer-centered nearly isolated boxes. Determine the legal radius interval.

    Scan actual and missing centers in a rectangle reaching the first exterior
    row in latitude, and at least 3 nominal radii in longitude on either side.
    A disk including all component pixels and no extra pixels is connected.
    """
    y0,y1,x0,x1,seam=bounds.T
    n=int(round(nominal))
    height=y1-y0+1
    eligible=(height==2*n-1)&((x1-x0)%2==0)
    key=np.flatnonzero(eligible)
    y=(y0[key]+y1[key])//2
    x=((x0[key]+x1[key])//2)%grid.nx
    cy=(y0+y1)//2
    cx=((x0+x1)//2)%grid.nx
    yp,xp=np.divmod(ids,grid.nx)
    good=eligible[code]
    loc=code[good]
    d=grid.latitude(cy[loc])
    e=grid.latitude(yp[good])
    dx=(xp[good]-cx[loc]+grid.nx//2)%grid.nx-grid.nx//2
    q=np.sin(.5*(e-d))**2+np.cos(d)*np.cos(e)*np.sin(.5*grid.step*dx)**2
    lo=np.zeros(len(bounds))
    np.maximum.at(lo,loc,2.*np.arcsin(np.sqrt(q))/grid.step)
    lo=lo[key]
    hi=np.zeros(len(key))
    dy=np.arange(-n,n+1)[None,:,None]
    dx=np.arange(-3*n,3*n+1)[None,None,:]
    for j in range(0,len(key),2500):
        s=slice(j,j+2500)
        yy=y[s,None,None]
        xx=x[s,None,None]
        # Before a disconnected component can enter a growing cap, a
        # missing pixel must enter it. This also holds for the periodic seam.
        full=mask[yy+dy,(xx+dx)%grid.nx]
        d=grid.latitude(yy)
        q=np.sin(.5*dy*grid.step)**2+np.cos(d)*np.cos(grid.latitude(yy+dy))*np.sin(.5*grid.step*dx)**2
        dist=2.*np.arcsin(np.sqrt(q))/grid.step
        hi[s]=np.where(~full,dist,np.inf).min(axis=(1,2))
        if ((hi[s]>n+1.e-8)&(lo[s]<hi[s])).any():
            raise ArithmeticError('radius beyond northern or southern edge')
    return key,lo,hi
