"""Z44g. Exclude intervals of arbitrary scale by individual failed pixels."""
from contextlib import ExitStack
from dataclasses import dataclass
import numpy as np
from scipy.ndimage import label,binary_dilation
from . import exclusion_radius as r

x,g,G=r.x,r.g,r.GRID
# Declinations selected after an exploratory scan. No independence is needed.
ROWS=[[(6,y) for y in (4134,2412,6330,2406)],
      [(12,y) for y in (3801,9078,6552,1698,8996)]+[(20,y) for y in (4456,7368)]]
GUARD=1.e-9
TIE=1.e-11


def pair(y,a,dx,n):
    """A normalized angular distance and an exact identifier up to symmetries."""
    i,j=sorted([abs(int(y)-G.equator),abs(int(a)-G.equator)])
    distance=r.distance(G,y,a-y,dx)/n
    return float(distance),(int(n),i,j,abs(int(a)-int(y)),abs(int(dx)))


def native(Y,X,A,B):
    s=G.step
    h=(np.sin((Y[:,None]-A)*s*.5)**2+
       np.cos(G.latitude(Y))[:,None]*np.cos(G.latitude(A))*np.sin((X[:,None]-B)*s*.5)**2)
    return 2.*np.arcsin(np.sqrt(h))/s


@dataclass
class Window:
    """One complete component and its certified exterior neighbors."""
    cid:int
    ns:list
    y:np.ndarray
    u:np.ndarray
    a:np.ndarray
    b:np.ndarray

    def __post_init__(self):
        self.pixel=native(self.y,self.u,self.y,self.u)
        outer=native(self.y,self.u,self.a,self.b)
        j=outer.argmin(axis=1)
        self.edge=outer[np.arange(len(j)),j]
        self.near=j
        self.vertical=np.any((self.u[:,None]==self.b)&(abs(self.y[:,None]-self.a)==1),axis=1)

    def upper(self):
        k=int(np.argmax(self.edge))
        p=self.near[k]
        value,key=pair(self.y[k],self.a[p],self.u[k]-self.b[p],min(self.ns))
        # Check that every possible center is blocked at this or a smaller
        # distance. A tie must be an exact reflection of the same angle.
        limit=r.distance(G,self.y,self.a[self.near]-self.y,self.b[self.near]-self.u)/min(self.ns)
        for i in np.flatnonzero(limit>=value-TIE):
            j=self.near[i]
            if pair(self.y[i],self.a[j],self.u[i]-self.b[j],min(self.ns))[1]!=key:
                raise ArithmeticError('upper distance ambiguity')
        return value,key

    def exclude(self,left,first_vertical=False):
        """For f>left, compute the nearest possible center for each pixel.

        Allow slightly too many centers. When testing the first S interval
        separately use the exact one-row distance on every meridian.
        """
        best=np.full(len(self.y),np.inf)
        winners=np.zeros((len(self.y),2),int)
        nlive=0
        for n in self.ns:
            keep=self.edge/n>=left-GUARD
            if first_vertical:
                if self.ns!=[6] or left!=1./6:
                    raise ValueError('only for subtraction at a one-pixel radius')
                keep&=~self.vertical
            choice=np.flatnonzero(keep)
            nlive+=len(choice)
            if not len(choice):
                continue
            mat=self.pixel[choice]
            site=choice[np.argmin(mat,axis=0)]
            gap=self.pixel[site,np.arange(len(self.y))]/n
            change=gap<best
            winners[change,0]=site[change]
            winners[change,1]=n
            best[change]=gap[change]
        p=int(best.argmax())
        k,n=winners[p]
        if not np.isfinite(best[p]):
            raise ArithmeticError('all sites excluded before reaching the valid model')
        d,key=pair(self.y[k],self.y[p],self.u[k]-self.u[p],n)
        if abs(d-best[p])>TIE:
            raise ArithmeticError('distance disagreement')
        return d,key,p,k,n,nlive

    def check(self,left,right,p,key,first_vertical=False):
        """Verify a proposed rejection interval directly with atan2 distances."""
        near=self.near
        good=r.distance(G,self.y,self.a[near]-self.y,self.b[near]-self.u)
        fail=r.distance(G,self.y,self.y[p]-self.y,self.u[p]-self.u)
        if first_vertical:
            # If an exterior vertical neighbor exists, take exactly that one.
            good[self.vertical]=1.
        gap=1.
        equal=0
        for n in self.ns:
            keep=good/n>left-GUARD*.5
            if first_vertical:
                keep&=~self.vertical
            edge=keep&(fail/n<=right+TIE)
            for k in np.flatnonzero(edge):
                if pair(self.y[k],self.y[p],self.u[k]-self.u[p],n)[1]!=key:
                    raise ArithmeticError('non-equivalent limiting distance')
                equal+=1
            gap=min(gap,float(np.min(fail[keep&~edge]/n-right,initial=1.)))
        if equal==0 or gap<=TIE:
            raise ArithmeticError('no strict witness')
        return equal,gap


def window(image,z,j,n,y):
    sel=(z['y']==y)&(z['radius']==n*x.SCALE)&(z['private']>0)
    sel&=(z['forced'][z['component']]==1)&(z['kind'][z['component']]==0)
    k=int(np.flatnonzero(sel)[0])
    cid=z['component'][k]
    y0,y1,x0,x1,seam=z['bounds'][cid]
    if seam or min(y0,x0)<1 or y1>=G.ny-1 or x1>=G.nx-1:
        raise ValueError('unsupported certificate box')
    Y,X=np.mgrid[y0-1:y1+2,x0-1:x1+2]
    data=image[Y,X]==129
    lab,_=label(data,np.ones((3,3),bool))
    value=lab[y-y0+1,z['x'][k]-x0+1]
    mask=lab==value
    exterior=binary_dilation(mask,structure=np.ones((3,3)))&~mask
    if (value==0 or mask.sum()!=z['count'][cid] or np.any(data[exterior])
        or np.any(mask[[0,-1]]) or np.any(mask[:,[0,-1]])):
        raise ValueError('incomplete component')
    return Window(cid,x.RADII[j],Y[mask],X[mask],Y[exterior],X[exterior])


def chain(name,j,windows,small,out):
    upper,key_high=min(w.upper() for w in windows)
    left=small
    for stage in range(100):
        first=(j==0 and stage==0)
        d,key,p,k,n,alive,w=max([(*v.exclude(left,first),v) for v in windows],key=lambda t:t[0])
        if not d>left+2*GUARD:
            raise ArithmeticError('gap between rejected intervals')
        ties,gap=w.check(left,d,p,key,first)
        out.append(dict(mask=name,step=stage,component=w.cid,sites=len(w.y)*len(w.ns),alive=alive,
           pixel_y=w.y[p],pixel_x=w.u[p],site_y=w.y[k],site_x=w.u[k],nominal=n/2.,
           low=left,high=d,ties=ties,next_gap=gap))
        if d>.95:
            if not d<x.SCALE<upper<1.:
                raise ValueError('scale')
            return (d,key),(upper,key_high)
        left=d-GUARD
    raise ArithmeticError('chain')


def plateau(n,y,low,high):
    """Every site is unchanged on the low side. Only actual sites matter above."""
    left,key_low=low
    right,key_high=high
    w=g.disk(G,n*x.SCALE)
    row=np.arange(G.ny)[:,None]
    dy=np.arange(1-n,n)
    inside=r.distance(G,row,dy,w)/n
    outside=r.distance(G,row,dy,w+1)/n
    if (inside>=x.SCALE).any() or (outside<=x.SCALE).any():
        raise ArithmeticError('boundary')
    for a,b in zip(*np.nonzero(inside>=left-TIE)):
        if pair(a,a+dy[b],w[a,b],n)[1]!=key_low:
            raise ArithmeticError('another site could fit at smaller scale')
    used=np.zeros(G.ny,bool)
    used[y]=True
    for a,b in zip(*np.nonzero(used[:,None]&(outside<=right+TIE))):
        if pair(a,a+dy[b],w[a,b]+1,n)[1]!=key_high:
            raise ArithmeticError('candidate changes at larger scale')
    return dict(nominal=n/2.,rows=G.ny,sites=len(y),site_rows=used.sum(),
        low=left,high=right,inner_max=inside.max(),outer_min=outside[used].min(),
        potential_changes=(outside<right-TIE).sum(),
        candidate_changes=(outside[y]<right-TIE).sum())


def small_bound(radius):
    """Maximum pixel count for open radii <= 1 or 2 pixel spacings."""
    if radius not in (1,2):
        raise ValueError('integer radius small branch')
    y=np.arange(G.ny)[:,None,None]
    step=np.arange(1-radius,radius)[None,:,None]
    dx=np.arange(-10,11)[None,None,:]
    d=r.distance(G,y,step,dx)
    if np.any(d[:,:,[0,-1]]<=radius) or np.any(abs(d[:,:,11:]-radius)<TIE):
        # At the equator longitude is itself a great circle.
        near=np.where(abs(d-radius)<TIE)
        for a,i,b in zip(*near):
            if a!=G.equator or step[0,i,0]!=0 or abs(b-10)!=radius:
                raise ArithmeticError('unresolved distance tie')
        if np.any(d[:,:,[0,-1]]<=radius):
            raise ArithmeticError('incomplete disk')
    return int(np.max((d<radius-TIE).sum(axis=(1,2))))


def run():
    x.pr.check_inputs(x.FILES)
    out=dict(chain=[],plateau=[],scale=[])
    with ExitStack() as stack:
        _,images=x.load(stack)
        for j,(name,z) in enumerate(zip(x.NAMES,x.collect(read_only=True))):
            samples=[window(images[j+1],z,j,n,y) for n,y in ROWS[j]]
            small=[1./6,.1][j]
            lo,hi=chain(name,j,samples,small,out['chain'])
            for n in x.RADII[j]:
                q=plateau(n,z['y'][z['radius']==n*x.SCALE],lo,hi)
                out['plateau'].append(dict(mask=name,**q))
            max_pixels=small_bound([1,2][j])
            lower=(int(z['count'].sum())+max_pixels-1)//max_pixels
            a=dict(mask=name,examples=len(samples),small=small,max_pixels=max_pixels,
                min_small=lower,lower=lo[0],upper=hi[0],upper_component=min(samples,key=lambda w:w.upper()).cid)
            print(a,flush=True)
            out['scale'].append(a)
    r.finish(out)


if __name__=='__main__':
    run()
