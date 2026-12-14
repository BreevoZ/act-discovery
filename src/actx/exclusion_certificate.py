"""Z44c. Independent full-raster reconstruction and certificates for the ACT masks."""
from contextlib import ExitStack
import numpy as np
from . import exclusion_radius as r

x,g=r.x,r.g
GRID=r.GRID


def render(grid,mask,candidates,scale=x.SCALE,batch=768):
    """Evaluate candidate disks by explicit trigonometric distance to every local pixel.

    Return flat failed pixel IDs, the compressed incidence matrix, angular
    thresholds of all memberships, and a bound on the first good pixel.
    """
    ids=np.flatnonzero(mask).astype(np.int32)
    ps,ds,ms,hs=[],[],[],[]
    sizes=candidates['radius']/scale
    nominal=np.rint(sizes).astype(int)
    np.testing.assert_allclose(sizes,nominal,rtol=0.,atol=1.e-10)
    if np.any(np.diff(nominal)<0):
        raise ValueError('expected grouped sizes')
    for n in np.unique(nominal):
        indices=np.flatnonzero(nominal==n)
        for start in range(0,len(indices),batch):
            k=indices[start:start+batch]
            y=candidates['y'][k,None,None]
            u=candidates['x'][k,None,None]
            if np.any((y-n<0)|(y+n>=grid.ny)):
                raise ValueError('clipped center')
            # Beyond n vertical offsets a cap of scale <= 1 cannot reach.
            w=int(np.ceil(n/np.cos(np.max(abs(grid.latitude(y)))+grid.step*n)))+1
            if 2*w+1>=grid.nx:
                raise ValueError('ambiguous longitude')
            dy=np.arange(-n,n+1,dtype=np.int32)[None,:,None]
            dx=np.arange(-w,w+1,dtype=np.int32)[None,None,:]
            dist=r.distance(grid,y,dy,dx)/n
            if (dist[:,:,[0,-1]]<=1.).any():
                raise ValueError('short horizontal margin')
            iy=y+dy
            ix=(u+dx)%grid.nx
            bad=mask[iy,ix]
            outer=np.where(bad,np.inf,dist).min(axis=(1,2))
            if np.any(outer<scale):
                raise ArithmeticError('candidate adds a good pixel')
            inside=dist<scale
            val=dist[inside]
            flat=(iy*grid.nx+ix)[inside]
            p=np.searchsorted(ids,flat).astype(np.int32)
            np.testing.assert_array_equal(ids[p],flat)
            ps.append(p)
            ds.append(val)
            ms.append(inside.sum(axis=(1,2)))
            hs.append(np.minimum(1.,outer))
    return (ids,np.r_[0,np.cumsum(np.concatenate(ms))],
            np.concatenate(ps),np.concatenate(ds),np.concatenate(hs))


def private(ind,idx,keep,n):
    """First pixel index that would be lost if a selected site were removed."""
    select=np.repeat(keep,np.diff(ind))
    degree=np.bincount(idx[select],minlength=n)
    val=(degree[idx]==1)&select
    p=np.minimum.reduceat(np.where(val,idx,n),ind[:-1])
    return degree,p,np.add.reduceat(val.astype(np.int32),ind[:-1])


def pack(a):
    """Pairwise disjoint sets of sites among the remaining pixel constraints."""
    order=np.argsort(a.sum(axis=1),kind='stable')
    taken=np.zeros(a.shape[1],bool)
    used=[]
    for j in order:
        if not (taken&a[j]).any():
            used.append(j)
            taken|=a[j]
    used=np.asarray(used,int)
    if (a[used].sum(axis=0)>1).any():
        raise ArithmeticError('not disjoint')
    return used


def greedy(a):
    """Maximum new coverage with deterministic ties, then reverse deletion."""
    keep=np.ones(len(a),bool)
    order=[]
    while keep.any():
        counts=a[keep].sum(axis=0)
        j=int(np.argmax(counts))
        if counts[j]==0:
            raise ValueError('impossible requirement')
        keep&=~a[:,j]
        order.append(j)
    depth=a[:,order].sum(axis=1)
    take=[]
    for j in order[::-1]:
        if (depth[a[:,j]]>1).all():
            depth-=a[:,j]
        else:
            take.append(j)
    assert (depth>0).all()
    return np.asarray(take[::-1],int)


def extend(z,ind,idx,n):
    req=z['private']>0
    degree,_,_=private(ind,idx,req,n)
    needed=degree==0
    if needed.sum()!=z['needed'].sum():
        raise ArithmeticError('forced coverage')
    selected=req.copy()
    packed=[]
    summaries=[]
    if needed.any():
        active=needed[idx]
        pix=idx[active]
        site=np.repeat(np.arange(len(req),dtype=np.int32),np.diff(ind))[active]
        group=z['component'][site]
        for i in np.unique(group):
            use=group==i
            pending,u=np.unique(pix[use],return_inverse=True)
            candidates,v=np.unique(site[use],return_inverse=True)
            if len(pending)*len(candidates)>25_000_000:
                raise ArithmeticError('large residual')
            a=np.zeros((len(pending),len(candidates)),bool)
            a[u,v]=True
            if np.any(a.sum(axis=1)<2) or len(a)!=z['needed'][i]:
                raise ArithmeticError('already forced')
            lower=pack(a)
            upper=greedy(a)
            if len(lower)>len(upper):
                raise ArithmeticError('cover')
            packed.extend(pending[lower].tolist())
            selected[candidates[upper]]=True
            # No selected supplement is logically required. Removing any
            # one from the full candidate set still permits another cover.
            if np.any(a[:,upper].sum(axis=1)==0):
                raise ArithmeticError('uncovered')
            summaries.append(dict(component=i,uncovered=len(a),candidates=a.shape[1],
                  forced=z['forced'][i],extra_lower=len(lower),extra_upper=len(upper)))
    return selected,np.asarray(packed,dtype=int),summaries


def record(name,z,mask,out):
    ids,ind,idx,dist,outer=render(GRID,mask,z)
    nc=len(z['y'])
    n=len(ids)
    np.testing.assert_array_equal(np.diff(ind),z['pixels'])
    all_sites=np.ones(nc,bool)
    depth,proof,count=private(ind,idx,all_sites,n)
    np.testing.assert_array_equal(count,z['private'])
    np.testing.assert_array_equal(np.bincount(depth),z['depth'])
    if (depth==0).any():
        raise ArithmeticError('not a cover')
    selected,packed,limits=extend(z,ind,idx,n)
    required=z['private']>0
    cover,lone,exclusive=private(ind,idx,selected,n)
    np.testing.assert_array_equal(exclusive>0,selected)
    # The result from direct distances must represent both states of every
    # native pixel, not just the count of failures.
    reconstructed=np.zeros(mask.shape,bool)
    reconstructed.ravel()[ids[cover>0]]=True
    if not np.array_equal(reconstructed,mask):
        raise ArithmeticError('reconstruction')
    # The packed constraints for the additions and the private witnesses of
    # the mandatory part must jointly require distinct sites.
    packed_all=np.r_[proof[required],packed]
    want=np.zeros(n,bool)
    want[packed_all]=True
    if np.add.reduceat(want[idx].astype(int),ind[:-1]).max()>1:
        raise ArithmeticError('packing conflict')
    fmin=[]
    for take in [all_sites,selected,required]:
        nearest=np.full(n,np.inf)
        active=np.repeat(take,np.diff(ind))
        np.minimum.at(nearest,idx[active],dist[active])
        missing=np.isinf(nearest).sum()
        fmin.append((nearest[nearest<np.inf].max(),outer[take].min(),missing))
    for i,label in enumerate(['all','selected','mandatory']):
        low,high,miss=fmin[i]
        out['range'].append(dict(mask=name,cover=label,lower=low,upper=high,missing=miss))
        if not (low<x.SCALE<=high):
            raise ArithmeticError('scale')
    out['certificate'].append(dict(mask=name,candidates=nc,mandatory=required.sum(),
         lower=len(packed_all),upper=selected.sum(),redundant=nc-selected.sum(),
         exact_components=np.count_nonzero(z['kind']==0),
         private_count=exclusive.sum(),smallest=exclusive[selected].min(),
         covered=np.count_nonzero(cover),extra=0,missing=0,
         area_pixels=mask.size,ambiguous=len(limits)))
    out['complex'].extend(dict(mask=name,**row) for row in limits)
    out['packing'].extend(dict(mask=name,pixel=int(p)) for p in ids[packed])
    # If the site is mandatory, use its witness among all candidates, which
    # remains private after restricting to the selected cover.
    certificate=np.where(required,proof,lone)
    witness=np.where(selected,ids[np.minimum(certificate,n-1)],-1)
    return dict(mask=np.full(nc,name),site=np.arange(nc),component=z['component'],
         nominal=np.rint(z['radius']/(2.*x.SCALE)).astype(int),y=z['y'],x=z['x'],
         inside=z['placed'].astype(int),other=z['overlap'].astype(int),
         pixels=z['pixels'],private=z['private'],selected=selected.astype(int),
         witness=witness)


def run():
    out=dict(certificate=[],range=[],complex=[],packing=[])
    frames=[]
    x.pr.check_inputs(x.FILES)
    with ExitStack() as stack:
        grid,images=x.load(stack)
        if grid!=GRID:
            raise ValueError('geometry')
        for j,(name,z) in enumerate(zip(x.NAMES,x.collect(read_only=True))):
            frames.append(record(name,z,images[j+1]==129,out))
    out['sites']={key:np.concatenate([v[key] for v in frames]) for key in frames[0]}
    print(out['certificate'])
    print(out['range'])
    r.finish(out)


if __name__=='__main__':
    run()
