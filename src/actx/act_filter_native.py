"""Z117. Compensated dual coefficients and reference apertures on native ACT grid."""
from contextlib import ExitStack
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from astropy.io import fits
from astropy.wcs import WCS
from . import racs_survivor_sample as sample,microwave_extract as im
from .compact import ROOT,signature,write_csv

z=sample.d
pr=z.pr
PATH=z.PATH.with_name('act_offset_dual.npz')
RADII=z.RADII
MAPS=z.MAPS
SIGMA=1.6/np.sqrt(8.*np.log(2.))
# Half-pixel row displacement between the mask and the science map.
CAP=3.45
K=5
M=K+len(RADII)


def write(name,t):
    write_csv(ROOT/'results'/('act_filter_'+name+'.csv'),pd.DataFrame(t))


def layout(ra,dec):
    """Padded rectangle with exact great-circle radii in arcmin."""
    if np.ndim(ra)!=1 or len(ra)!=len(dec) or np.any(abs(dec)>56.):
        raise ValueError('native directions')
    dy,dx=np.mgrid[-7:8,-13:14]
    width=2.*np.arcsin(np.sin(CAP*im.ARCMIN/2.)/np.cos(np.deg2rad(56.1)))
    if width>=13.5*im.STEP or CAP*im.ARCMIN>=7.5*im.STEP:
        raise ValueError('padded box')
    u=((21600.-120.*ra)%im.NX)[:,None]
    v=(7559.5+120.*dec)[:,None]
    col=np.floor(u+.5).astype(int)+dx.ravel()
    row=np.floor(v+.5).astype(int)+dy.ravel()
    area=np.cos((row-7559.5)*im.STEP)
    hav=np.sin(.5*im.STEP*(row-v))**2
    hav+=np.cos(np.deg2rad(dec))[:,None]*area*np.sin(.5*im.STEP*(col-u))**2
    r=2.*np.arcsin(np.sqrt(hav))/im.ARCMIN
    return col%im.NX,row,r,area


def basis(r):
    x=.5*(r/SIGMA)**2
    b=np.exp(-x)
    a,p=np.ones_like(x),1.-2.*x
    ans=[b,2.*(x-1.)*b]
    for j in range(2,K):
        a,p=p,((2.*j-1.-2.*x)*p-(j-1.)*a)/j
        ans.append(p*b)
    return np.stack(ans+[np.ones_like(x)],axis=-1)


def kernels(r,area):
    """Area-weighted least squares dual and unit-response compensated disks."""
    if r.ndim!=2 or area.shape!=r.shape or np.any(area<=0.) or not np.isfinite(r+area).all():
        raise ValueError('native support')
    design=basis(r)
    xt=design.swapaxes(1,2)*(area*(r<=CAP))[:,None,:]
    gram=xt@design
    if np.any(np.diagonal(gram,axis1=1,axis2=2)<=0):
        raise ValueError('empty')
    dual=np.linalg.solve(gram,xt)
    residual=np.max(abs(dual@design-np.eye(K+1)),axis=(1,2))
    result=[]
    for radius in RADII:
        disk=area*(r<=radius)
        outer=area*((r>radius)&(r<=radius*np.sqrt(2.)))
        if np.any(np.minimum(disk.sum(axis=1),outer.sum(axis=1))<=0.):
            raise ValueError('empty reference')
        result.append(disk/disk.sum(axis=1,keepdims=True)-
                      outer/outer.sum(axis=1,keepdims=True))
    raw=np.stack(result,axis=1)
    gain=(raw@design[:,:,:1])[:,:,0]
    if np.any(gain<=0.):
        raise ValueError('point gain')
    ap=raw/gain[:,:,None]
    slope=(ap@design[:,:,1:2])[:,:,0]
    w=np.concatenate([dual[:,:K],ap],axis=1)
    residual=np.maximum(residual,np.max(abs(w.sum(axis=2)),axis=1))
    if np.any(residual>3.e-11) or not np.isfinite(w).all():
        raise ArithmeticError('dual check')
    return w,gain,slope,residual,np.linalg.cond(gram)


def measure(ra,dec,masks,maps):
    col,row,r,area=layout(ra,dec)
    outer=(r<=3.5)&(r>CAP)
    fail=~im.masks_at(masks,col[outer],row[outer])[1]
    rim=np.array([np.sum(r<=3.5),len(np.unique(np.nonzero(outer)[0][fail])),
                  fail.sum(),np.min(r[outer][fail],initial=4.)])
    valid=r<=CAP
    ind=row[valid],col[valid]
    if not im.masks_at(masks,ind[1],ind[0])[1].all():
        raise ValueError('mask')
    w,*rest=kernels(r,area)
    fields=np.zeros((*r.shape,len(MAPS)))
    fields[valid]=np.stack([layer[ind].astype(float)*fac for layer,fac in
                  zip(maps,im.SCALES,strict=True)],axis=-1)
    return (w@fields).swapaxes(1,2),*rest,rim

def audit(ra,dec,maps,value):
    """Independent WCS, angular distances, polynomial evaluation and QR/SVD solve."""
    hdr=WCS(fits.getheader(im.x.raw('y4')))
    x,y=hdr.world_to_pixel_values(ra,dec)
    dy,dx=np.mgrid[-11:12,-21:22]
    u=(np.rint(x).astype(int)[:,None]+dx.ravel())%im.NX
    v=np.rint(y).astype(int)[:,None]+dy.ravel()
    lon,lat=hdr.pixel_to_world_values(u,v)
    dist=np.rad2deg(angular_separation(*map(np.deg2rad,[ra[:,None],dec[:,None],lon,lat])))*60.
    use=dist<=CAP
    if np.any(use&((abs(dy.ravel())==11)|(abs(dx.ravel())==21))):
        raise ArithmeticError('WCS padding')
    diff=np.zeros((len(MAPS),M))
    for i,g in enumerate(use):
        idx=v[i,g],u[i,g]
        r=dist[i,g]
        a=np.cos(np.deg2rad(lat[i,g]))
        x=(r/SIGMA)**2
        t=np.polynomial.laguerre.lagvander(x,K-1)*np.exp(-x[:,None]/2.)
        t[:,1]=-t[:,1]-t[:,0]
        d=np.c_[t,np.ones(len(a))]
        y=np.column_stack([scale*h[idx].astype(float) for scale,h in
                     zip(im.SCALES,maps,strict=True)])
        q=np.sqrt(a)[:,None]
        b=np.linalg.lstsq(d*q,y*q,rcond=None)[0][:K]
        res=[]
        for rad in RADII:
            xy=np.column_stack([y,t[:,0]])
            sel=r<=rad
            ann=(r>rad)&(r<=np.sqrt(2.)*rad)
            def avg(k):
                return np.average(xy[k],weights=a[k],axis=0)
            raw=avg(sel)-avg(ann)
            res.append(raw[:-1]/raw[-1])
        row=np.vstack([b,res]).T
        diff=np.maximum(diff,abs(row-value[i]))
    if np.any(diff>2.e-7):
        raise ArithmeticError('WCS reference')
    return diff


def controls(w,t):
    main,left=sample.positions(t['flags'],'main')
    other,right=sample.positions(t['flags'],'ref24')
    keep=main&other
    good=np.column_stack([left,right])&keep[:,None]
    ra,dec=z.directions(w)
    return good,ra[:,1:],dec[:,1:]


def calculate(ra,dec,ref,allowance):
    """Sorted scans keep the native memory maps local. Never store cutouts."""
    pr.check_inputs(z.a.e.FILES+MAPS)
    order=np.argsort(dec,kind='stable')
    n=len(order)
    y=np.empty((n,len(MAPS),M))
    gain,slope=np.empty((2,n,len(RADII)))
    error,condition=np.empty((2,n))
    edge=np.array([0.,0.,0.,4.])
    with ExitStack() as stack:
        masks,maps=im.images(stack)
        for i in range(0,n,256):
            j=order[i:i+256]
            y[j],gain[j],slope[j],error[j],condition[j],rim=measure(ra[j],dec[j],masks,maps)
            edge[:3]+=rim[:3]
            edge[3]=min(edge[3],rim[3])
            if i%16384==0:
                print('native positions',i+len(j),n,flush=True)
        delta=np.max(abs(y[:,:,K:]*gain[:,None,:]-ref),axis=0)
        if np.any(delta>allowance+1.e-9):
            raise ArithmeticError('aperture disagreement')
        test=np.unique(np.r_[np.linspace(0,n-1,142,dtype=int),np.argsort(condition)[-12:],
                  np.argsort(abs(ra-180.))[:12],np.argsort(abs(y[:,0,0]))[-12:]])
        diff=audit(ra[test],dec[test],maps,y[test])
    return dict(value=y,gain=gain,slope=slope,error=error,condition=condition,
                delta=delta,diff=diff,checked=len(test),rim=edge)


def collect(create=False,rebuild=False):
    w,t=z.collect()
    good,ra,dec=controls(w,t)
    x,y=ra[good],dec[good]
    key=signature(Path(__file__),Path(sample.__file__),z.version(),x,y,good)
    def compute():
        return calculate(x,y,t['field'][:,1:][good],t['rounding'])
    if not create and not PATH.exists():
        raise ValueError('run act_filter_native')
    rec=pr.cached(PATH,key,compute)
    if rebuild:
        rebuilt=compute()
        for k in rebuilt:
            np.testing.assert_array_equal(rebuilt[k],rec[k])
        print('native reconstruction',signature(*rec.values()),flush=True)
    assert rec['value'].shape==(good.sum(),len(MAPS),M)
    if np.any(rec['error']>3.e-11) or not all(np.isfinite(v).all() for v in rec.values()):
        raise ArithmeticError('stored coefficients')
    return w,t,good,rec


def run(rebuild=False):
    w,t,g,rec=collect(True,rebuild)
    if rebuild:
        return
    print('control checkpoint',PATH.stat().st_size,flush=True)
    rows=[]
    for j,name in enumerate(MAPS):
        for k,r in enumerate(RADII):
            rows.append(dict(layer=name,radius=r,n=g.any(axis=1).sum(),positions=g.sum(),
                attempted=rec['rim'][0],affected=rec['rim'][1],bad=rec['rim'][2],nearest=rec['rim'][3],
                offsets12=g[:,:4].sum(),offsets24=g[:,4:].sum(),checked=int(rec['checked']),
                dual_error=rec['error'].max(),condition=rec['condition'].max(),
                wcs_dual=rec['diff'][j,:K].max(),wcs_reference=rec['diff'][j,K+k],
                z92=rec['delta'][j,k],allowed=t['rounding'][j,k],bytes=PATH.stat().st_size,
                gain=rec['gain'][:,k].mean(),d=rec['slope'][:,k].mean(),
                d_min=rec['slope'][:,k].min(),d_max=rec['slope'][:,k].max()))
    write('precision',rows)
    print(pd.DataFrame(rows).round(6).to_string(index=False))


if __name__=='__main__':
    if sys.argv[1:] not in ([],['--rebuild']):
        raise SystemExit('optional --rebuild only')
    run(bool(sys.argv[1:]))
