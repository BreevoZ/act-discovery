"""Z44f. Hold the inversion fixed and inject exact and misspecified exclusions.

All distances are in 0.5 arcmin spacings unless explicitly converted. Each
artificial field occupies a disjoint cell. Longitude wraps within the strip.
"""
import numpy as np
from . import exclusion_grid as g, exclusion_radius as r

SEED=760143
MODES=['snapped','continuous','nominal','clipped']
S=['one','repeat','pair_0.2','pair_1','pair_3','pair_5','crowd']
I=['small','large','embedded','exposed','small_pair']


def fields(name):
    if name=='S':
        pitch,labels=80,S*3
    elif name=='I':
        pitch,labels=240,I
    else:
        raise ValueError(name)
    rng=np.random.default_rng(SEED+(name=='I'))
    grid=g.Grid(10320,len(labels)*pitch,7560)
    boxes=[]
    rows=[]
    for i,y in enumerate(range(pitch//2,grid.ny-pitch//2+1,pitch)):
        for k in range(len(labels)):
            key=labels[(i+k)%len(labels)]
            x=k*pitch
            b=len(boxes)
            boxes.append(key)
            base=6 if name=='S' else 20 if key in ('large','embedded','exposed') else 12
            a,c=rng.uniform(-.5,.5,2)
            rows.append((b,base,y+a,x+c))
            if key in ('large','small','one'):
                continue
            if key=='repeat':
                rows.append(rows[-1])
                continue
            if key=='crowd':
                # Five neighbors with the central source inside two arcmin.
                radii=rng.uniform(0.,4.,5)
            elif key.startswith('pair_'):
                radii=[2.*float(key.split('_')[1])]
            else:
                radii=[dict(embedded=4.,exposed=14.,small_pair=8.)[key]]
            for t in radii:
                theta=rng.uniform(0.,2.*np.pi)
                dy=t*np.sin(theta)
                dx=t*np.cos(theta)/np.cos(grid.latitude(y+a))
                rows.append((b,6 if name=='S' else 12,y+a+dy,x+c+dx))
    return grid,pitch,np.array(boxes),np.array(rows)


def render(grid,pitch,rows,mode):
    """Render by the Vincenty angle. No row spans or erosion."""
    if mode not in MODES:
        raise ValueError(mode)
    mask=np.zeros((grid.ny,grid.nx),bool)
    for b,n,a,c in rows:
        j,k=divmod(int(b),grid.nx//pitch)
        y0=j*pitch+pitch//2
        x0=k*pitch
        if mode!='continuous':
            a,c=round(a),round(c)
        radius=n*(1. if mode=='nominal' else .99)
        y=np.arange(int(a)-int(n)-1,int(a)+int(n)+3)[:,None]
        x=np.arange(int(c)-int(n)*3-1,int(c)+int(n)*3+3)
        d=(x-c)*grid.step
        la=grid.latitude(y)
        ref=grid.latitude(a)
        u=np.cos(la)*np.sin(d)
        v=np.sin(la)*np.cos(ref)-np.cos(la)*np.sin(ref)*np.cos(d)
        w=np.sin(la)*np.sin(ref)+np.cos(la)*np.cos(ref)*np.cos(d)
        angle=np.arctan2(np.hypot(u,v),w)/grid.step
        good=angle<radius-1.e-9
        if good[[0,-1]].any() or good[:,[0,-1]].any():
            raise ArithmeticError('rendering boundary')
        if mode=='clipped':
            good&=y>=y0
        p,q=np.nonzero(good)
        yy=y[p,0]
        xx=x[q]
        if (abs(yy-y0)>=pitch//2-1).any() or (abs(xx-x0)>=pitch//2-1).any():
            raise ArithmeticError('fields touch')
        mask[yy,xx%grid.nx]=True
    return mask


def offset(grid,rows):
    """Great circle separation to the nearest grid site by coordinate rounding."""
    _,_,a,c=rows.T
    y=np.rint(a)
    x=np.rint(c)
    h=(np.sin((y-a)*grid.step/2.)**2+np.cos(grid.latitude(y))*np.cos(grid.latitude(a))*
       np.sin((x-c)*grid.step/2.)**2)
    return 30.*2.*np.arcsin(np.sqrt(h))/grid.step


def stats(name,grid,pitch,boxes,rows,mode):
    mask=render(grid,pitch,rows,mode)
    z,data=g.invert(mask,grid,np.asarray(r.x.RADII[r.x.NAMES.index(name)])*.99)
    ids,comp=data[:2]
    def field(y,x):
        return y//pitch*(grid.nx//pitch)+((x+pitch//2)%grid.nx)//pitch
    box=field(*np.divmod(ids,grid.nx))
    def count(i):
        return np.bincount(i,minlength=len(boxes))
    first=np.unique(comp,return_index=True)[1]
    cb=box[first]
    if not np.array_equal(box,cb[comp]) or np.any(count(cb)==0):
        raise ArithmeticError('component mix or lost field')
    fail=count(cb[z['kind']==2])>0
    amb=(count(cb[z['kind']==1])>0)&~fail
    if mode=='snapped' and fail.any():
        raise ArithmeticError('inexact inversion')
    forced=z['private']>0
    sb=cb[z['component']]
    use=forced&~fail[sb]
    def key(radius,y,x):
        return (np.rint(radius).astype(np.int64)*grid.ny+np.rint(y).astype(np.int64))*grid.nx+np.rint(x).astype(np.int64)%grid.nx
    truth=key(*rows[:,1:].T)
    true,first=np.unique(truth,return_index=True)
    rb=rows[:,0].astype(int)
    tb=rb[first]
    sites=key(z['radius']/.99,z['y'],z['x'])
    bad=~np.isin(sites,true)
    if mode=='snapped' and ((bad&forced).any() or not np.isin(true,sites).all()):
        raise ArithmeticError('spurious required site or lost candidate')
    found=np.isin(true,sites[use])
    err=offset(grid,rows)
    out=[]
    for label in sorted(set(boxes)):
        sel=boxes==label
        def times(index):
            return np.count_nonzero(sel[index])
        t=sel[rb]
        out.append(dict(mask=name,trial=mode,field=label,fields=sel.sum(),
           wrapped=times(cb[z['bounds'][:,4]>0]),components=times(cb),
           pixels=times(box),missing=z['missing'][sel[cb]].sum(),
           impossible=fail[sel].sum(),ambiguous=amb[sel].sum(),
           exact=(~fail[sel]).sum(),inputs=t.sum(),distinct_grid=times(tb),
           candidates=times(sb),required=times(sb[use]),correct_grid=times(tb[found]),
           spurious_grid=times(sb[use&bad]),median_arcsec=np.median(err[t]),
           p95_arcsec=np.percentile(err[t],95),max_arcsec=err[t].max()))
    return out


def run():
    out=[]
    for name in ['S','I']:
        params=fields(name)
        for mode in MODES:
            q=stats(name,*params,mode)
            print(name,mode,*[sum(a[k] for a in q) for k in ['fields','exact','required','spurious_grid']],flush=True)
            out.extend(q)
    r.finish(dict(injection=out))


if __name__=='__main__':
    run()
