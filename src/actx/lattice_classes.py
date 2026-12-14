"""Z46. Three-cell modulation and its imprint on the raw pixels of ACT masks."""
from contextlib import ExitStack
import numpy as np
import pandas as pd
from . import astrometry_centers as c, lattice_raw as a, astrometry_stats as m

x=c.x
Z=np.array([.5,-1.,.5])
V=np.array([1.,0.,-1.])
NAMES=['dx','dy','dy_minus_dx','cross','cov','qx','qy','ox','oy','oriented_cross',
       'oriented_cov','excess_q5','f2','f5','free']


def orient(ra,dec):
    """Exploratory boundaries from coarse histograms. Positive means more zeros."""
    return np.where((ra>=10.)&(ra<180.),-1,1),np.where(dec< -5.,-1,1)


def vector(u,y,ra,dec):
    wx,wy=orient(ra,dec)
    b,d=Z[u%3],Z[y%3]
    f,g=V[u%3]*wx,V[y%3]*wy
    return np.column_stack([np.ones(len(y)),b,d,b*d,f,g,f*g])


def summary(t):
    n,b,d,h,f,g,i=np.moveaxis(t,-1,0)
    b,d,h,f,g,i=[k/n for k in (b,d,h,f,g,i)]
    # Pure two-grid mixtures have E(Z)=0.5 f2 + 0.2 f5 and E(ZZ')=.25 f2+.04 f5.
    mean=.5*(b+d)
    f2=(h-.2*mean)/.15
    f5=(mean-.5*f2)/.2
    return np.stack([b,d,d-b,h,h-b*d,f,g,b-1.5*f,d-1.5*g,i,i-f*g,h-.2*mean,
                     f2,f5,1.-f2-f5],axis=-1)


def describe(out,name,key,u,y,ra,dec,width=6.,offset=0.):
    if len(y)<10:
        return
    v=vector(u,y,ra,dec)
    values=summary(v.sum(axis=0))
    cell=m.sky_blocks(ra,dec,width,offset)
    b,j=np.unique(cell,return_inverse=True)
    if len(b)<3:
        return
    by=np.zeros((len(b),v.shape[1]))
    np.add.at(by,j,v)
    loo=summary(v.sum(axis=0)-by)
    se=m.jack(values,loo)
    base=dict(mask=name,group=key,fields=len(y),width=width,offset=offset,blocks=len(b))
    out['classes'].append(dict(**base,**dict(zip(NAMES,values)),
                   **dict(zip(('se_'+k for k in NAMES),se))))
    if (width,offset)!=(6.,0.):
        return
    wx,wy=orient(ra,dec)
    for mode,xx,yy in [('native',u,y),('aligned',1+(u-1)*wx,1+(y-1)*wy)]:
        counts=a.counts(xx,yy)
        for iy in range(3):
            for ix in range(3):
                out['cells'].append(dict(**base,mode=mode,x=ix,y=iy,count=counts[iy,ix]))


def sample(out,name,t):
    keep=t['private']>0
    u=t['x'][keep].astype(int)
    y=t['y'][keep].astype(int)
    ra,dec=x.coordinates(y,u)
    for key,k in [('required',np.ones(len(y),bool)),('on_F',t['placed'][keep]),
                  ('on_other',t['overlap'][keep])]:
        describe(out,name,key,u[k],y[k],ra[k],dec[k])
    y,u,kind=c.classify(t)
    ra,dec=x.coordinates(y,u)
    l,b,w=c.region(ra,dec)
    east=(l>.5)&(l<179.5)&(abs(b)>20.)
    single=kind=='single'
    full=t['inside']==t['count']
    overlap=t['second']>0
    good=single&full&(~overlap if name=='S' else True)
    # Take the lower endpoint in each increasing array coordinate for axis pairs.
    u=np.floor(u).astype(int)
    y=np.floor(y).astype(int)
    tests=dict(single=single,full=single&full,clear=single&~overlap,
        outside=single&(t['inside']==0),intersect=single&overlap,eligible=good,
        east=good&east,west=good&w,remaining=good&~(east|w))
    for key in ('horizontal','vertical','diagonal','h2','v2'):
        tests[key]=kind==key
    for j in range(4):
        tests['ra'+str(j)]=single&(ra>=90*j)&(ra<90*(j+1))
        wx,wy=orient(ra,dec)
        tests['sector'+str(j)]=single&(wx==2*(j%2)-1)&(wy==2*(j//2)-1)
    for j in range(-70,30,10):
        tests['dec'+str(j)]=single&(dec>=j)&(dec<j+10)
    for key,k in tests.items():
        for width,offset in ([(6.,0.),(6.,3.),(12.,0.),(20.,10.)] if key in ('single','eligible')
                               else [(6.,0.)]):
            describe(out,name,key,u[k],y[k],ra[k],dec[k],width,offset)
    return single,u[single],y[single]


def histogram(u,y,width):
    """Sum all y-dependent longitude runs modulo three. No sampling of the image."""
    result=np.zeros((3,3),np.int64)
    for j in range(width.shape[1]):
        row=(y+j-width.shape[1]//2)%3
        w=width[y,j]
        for k in range(3):
            n=(u+w-k)//3-(u-w-k-1)//3
            np.add.at(result[:,k],row,n)
    return result


def transfer(out,name,im,geom,centers,t):
    """Disjoint single S disks only. Keep other components as a separate remainder."""
    single,u,y=centers
    mask=im==129
    ids=np.flatnonzero(mask).astype(np.int32)
    code,n,_=x.g.components(mask,ids)
    np.testing.assert_array_equal(t['count'],np.bincount(code,minlength=n))
    pixels=ids[single[code]]
    full=a.counts(ids%geom.nx,ids//geom.nx)
    real=a.counts(pixels%geom.nx,pixels//geom.nx)
    width=x.g.disk(geom,6.*x.SCALE)
    calc=histogram(u,y,width)
    np.testing.assert_array_equal(calc,real)
    # Move centers uniformly among all 9 sites in the same 3 x 3 cell.
    # Compare additive disk counts. At these hypothetical positions disks may intersect.
    null=sum(histogram(3*(u//3)+dx,3*(y//3)+dy,width) for dx in range(3) for dy in range(3))/9.
    for key,h in [('centers',a.counts(u,y)),('predicted',calc),('image',real),
                  ('uniform',null),('remaining',full-real),('all',full)]:
        for axis,values in [('x',h.sum(axis=0)),('y',h.sum(axis=1))]:
            z=(values@Z)/values.sum()
            v=(values@V)/values.sum()
            out['pixels'].append(dict(mask=name,group=key,axis=axis,n=values.sum(),r0=values[0],
                          r1=values[1],r2=values[2],deficit=z,imbalance=v,amp=np.hypot(z,v*np.sqrt(.75))))


def run():
    out=dict(classes=[],cells=[],pixels=[])
    x.pr.check_inputs(x.FILES)
    s,i=x.collect(read_only=True)
    ctr=sample(out,'S',s)
    sample(out,'I',i)
    with ExitStack() as stack:
        geom,images=x.load(stack)
        transfer(out,'S',images[1],geom,ctr,s)
    for k,rows in out.items():
        a.write(k,pd.DataFrame(rows))
    q=pd.DataFrame(out['classes'])
    print(q[(q.group=='single')&(q.width==6.)&(q.offset==0.)].to_string(index=False))
    print(pd.DataFrame(out['pixels']).to_string(index=False))


if __name__=='__main__':
    run()
