"""Z56. Dipoles on full, unmasked rings in the exterior of a common grid corner."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from . import microwave_label_pixel as p
from .compact import signature

a,m,rs=p.a,p.m,p.rs
BASE=m.BASE/'exterior'
OFF=2*p.OFF
INNER=4
NBIN=8
MAIN=4
# Maximum radius of any candidate disk plus change in center and row bracketing.
BOUND=3.+np.sqrt(2.)*.5+.25


def rays(x,y,nring):
    """Longitude-periodic pixel centers on [4, 4+nring) arcmin."""
    if BOUND>=INNER or np.any(x%3) or np.any(y%3):
        raise ValueError('candidate exclusion')
    r=INNER+nring
    phi=(y-7560.)*m.STEP
    maxlat=abs(phi).max()+r*m.ARCMIN
    width=int(np.ceil(np.arcsin(np.sin(r*m.ARCMIN)/np.cos(maxlat))/m.STEP))+1
    dy,dx=np.mgrid[-2*r-1:2*r+1,-width:width+1]
    du,dv=dx.ravel(),dy.ravel()
    lat=phi[:,None]+(dv+.5)*m.STEP
    d,u,v=a.distance(phi[:,None],lat,du*m.STEP)
    radius=2.*np.arcsin(np.sqrt(d)*.5)/m.ARCMIN
    take=(radius>=INNER)&(radius<r)
    if take[:,(abs(du)==width)|(abs(dv+.5)>2*r)].any():
        raise ValueError('truncated annulus')
    i,j=np.nonzero(take)
    h=radius[i,j]
    area=np.cos(lat[i,j])
    ring=np.floor(h).astype(int)
    step=nring*i+ring-INNER
    norm=np.hypot(u[i,j],v[i,j])
    g=[np.ones_like(h),h-ring-.5,u[i,j]/norm,v[i,j]/norm]
    col=(x[i]+du[j])%m.NX
    row=y[i]+dv[j]
    return step,row,col,area,g


def equations(idx,area,g,num):
    """Area-weighted Gram matrix. Fit a constant, a radial trend and two dipoles."""
    mat=np.zeros((num,4,4))
    for i,w in enumerate(g):
        for j in range(i+1):
            mat[:,i,j]=mat[:,j,i]=np.bincount(idx,area*w*g[j],minlength=num)
    return mat


def ring_batch(x,y,masks,maps,nring):
    size=(len(x),nring)
    num=len(x)*nring
    k,v,u,area,g=rays(x,y,nring)
    safe,clean=m.masks_at(masks,u,v)
    total=np.bincount(k,minlength=num)
    if total.min()<50:
        raise ValueError('ring sampling')
    footprint=np.bincount(k[~safe],minlength=num)==0
    full=np.bincount(k[~clean],minlength=num)==0
    # Geometry uses all pixel positions. Only read science pixels from complete rings.
    use=full[k]
    mat=equations(k,area,g,num)
    if (mat[:,0,0]<=0.).any() or np.linalg.cond(mat).max()>40.:
        raise ValueError('ill-conditioned ring')
    idx=v[use],u[use]
    right=np.zeros((num,4,4))
    keep=k[use]
    for j,(image,scale) in enumerate(zip(maps,m.SCALES,strict=True)):
        f=image[idx].astype(float)*(area[use]*scale)
        for h,z in enumerate(g):
            right[:,h,j]=np.bincount(keep,f*z[use],minlength=num)
    value=np.linalg.solve(mat,right).swapaxes(1,2)
    if not np.isfinite(value).all() or np.any(value[~full]!=0):
        raise ValueError('coverage leak')
    return (vshape(value,size),full.reshape(size),footprint.reshape(size),total.reshape(size))


def vshape(z,size):
    return z.reshape(*size,4,4)


def compute(x,y,masks,maps,nring):
    n=len(x)
    z=np.zeros((n,nring,4,4))
    flags=np.zeros((n,nring),bool)
    sky=flags.copy()
    pixels=np.zeros((n,nring),int)
    order=np.argsort(y,kind='stable')
    for i in range(0,n,96):
        k=order[i:i+96]
        z[k],flags[k],sky[k],pixels[k]=ring_batch(x[k],y[k],masks,maps,nring)
    return z,flags,sky,pixels


def reduce(site,masks,maps,trace=False):
    y,x=np.divmod(site,m.NX)
    z,valid,sky,n=compute(x,y,masks,maps,NBIN)
    out=np.zeros((len(x),4,MAIN,4,2))
    ok=np.zeros((len(x),4,MAIN),bool)
    for j,(du,dv) in enumerate(OFF[1:]):
        q,clear,_,_=compute((x+du)%m.NX,y+dv,masks,maps,MAIN)
        out[:,j]=q[:,:,:,2:]
        ok[:,j]=clear
        if trace:
            print('control',j+1,'of 4',clear.all(axis=1).sum(),flush=True)
    return dict(profile=z,valid=valid,sky=sky,pixels=n,control=out,available=ok)


def build(site):
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    with ExitStack() as stack:
        masks,maps=m.images(stack)
        return reduce(site,masks,maps,True)


def inputs(tag):
    d=p.collect(tag)
    return {k:d[k][d['strict']] for k in ['site','hit','label','orient','cosine','cell']}


def collect(tag,read_only=True):
    info=inputs(tag)
    key=signature(Path(__file__),Path(p.__file__),Path(a.__file__),Path(m.__file__),
                  m.pr.DATA/'checksums.json',m.pr.DATA/'sources.json',tag,info['site'])
    path=BASE/(tag+'.npz')
    if read_only and not path.exists():
        raise ValueError('run microwave_exterior_pixel first')
    d=m.pr.cached(path,key,lambda:build(info['site']))
    if not read_only:
        print(tag,len(info['site']),path.stat().st_size,flush=True)
    return dict(**info,**d)


def run():
    rows=[]
    for tag in p.q.rp.TAGS:
        d=collect(tag,False)
        both=d['available'].all(axis=-1).sum(axis=1)>=2
        for low,high in [(4,8),(5,8),(6,8),(8,12),(4,12)]+[(j,j+1) for j in range(4,12)]:
            sl=slice(low-INNER,high-INNER)
            valid=d['valid'][:,sl].all(axis=1)
            covered=d['sky'][:,sl].all(axis=1)
            px=d['pixels'][:,sl].sum(axis=1)
            rows.append(dict(tag=tag,low=low,high=high,sites=len(covered),covered=covered.sum(),
                 valid=valid.sum(),miss=(valid&~d['hit']).sum(),hit=(valid&d['hit']).sum(),
                 two_controls=(valid&both).sum(),pixels=px[valid].sum(),min_pixel=px[valid].min(),
                 max_pixel=px[valid].max(),guard_arcmin=INNER-BOUND))
            if (low,high)==(4,8):
                print(rows[-1],flush=True)
    a.h.write('exterior_coverage',rows)


if __name__=='__main__':
    run()
