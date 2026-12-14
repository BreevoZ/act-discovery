"""Z66. Independent WCS and mask enumeration of arbitrary native annuli."""
from contextlib import ExitStack
import numpy as np
from astropy.coordinates import angular_separation
from astropy.io import fits
from astropy.wcs import WCS
from . import radio_shell_data as s
from .microwave_center_rebuild import equal


def manual(ra,dec,masks,maps):
    wcs=WCS(fits.getheader(s.o.raw('y4')))
    cx,cy=wcs.world_to_pixel_values(ra,dec)
    a,b=np.mgrid[-15:16,-31:32]
    col=(np.floor(cx[:,None]+.5).astype(int)+b.ravel())%43200
    row=np.floor(cy[:,None]+.5).astype(int)+a.ravel()
    lon,lat=wcs.pixel_to_world_values(col,row)
    r=60.*np.rad2deg(angular_separation(*map(np.deg2rad,[ra[:,None],dec[:,None],lon,lat])))
    within=r<=5.5
    if np.any(within&((abs(a.ravel())==15)|(abs(b.ravel())==31))):
        raise ArithmeticError('edge of audit')
    for mask,key in zip(masks,s.b.b.b.LAYERS,strict=True):
        maskw=WCS(fits.getheader(s.o.raw(key)))
        u,v=maskw.world_to_pixel_values(lon[within],lat[within])
        for j in [np.floor(v).astype(int),np.ceil(v).astype(int)]:
            value=mask[j,np.rint(u).astype(int)%43200]
            if not (value>.99 if key=='mask4' else value==128).all():
                raise ArithmeticError('mask boundary')
    area=np.cos(np.deg2rad(lat))
    def intervals(values):
        out=[]
        for lo,hi in s.RANGES:
            w=area*((r>lo)|(lo==0.))*(r<=hi)
            out.append(np.sum(np.where(w>0.,values,0.)*w,axis=1)/w.sum(axis=1))
        return np.stack(out,axis=1)
    maps=np.stack([intervals(x[row,col].astype(float)*f)
            for x,f in zip(maps,[1.e6,1.,1.e6,1.e6],strict=True)],axis=1)
    ratio=[]
    for width in s.WIDTHS:
        f=2.**(-4.*(r/width)**2.)
        v=intervals(f)
        ratio.append((v[:,11]-v[:,12])/(v[:,14]-v[:,15]))
    return maps,np.stack(ratio,axis=1)


def audit(name,masks,maps):
    rng=np.random.default_rng(99874+s.b.b.AREAS.index(name))
    data=s.b.collect(name)
    keep,valid=s.a.selection(data,1)
    idx=np.flatnonzero(keep)
    x,y=s.b.positions(data['ra'][idx],data['dec'][idx])
    i,j=np.nonzero(np.column_stack([np.ones(len(idx),bool),valid[idx]]))
    ra,dec=x[i,j],y[i,j]
    t=np.unique(np.r_[rng.choice(len(ra),180,replace=False),np.argsort(dec)[:20],np.argsort(dec)[-20:],
                         np.argsort(abs(ra-180.))[:20]])
    a,b=manual(ra[t],dec[t],masks,maps)
    m,q=s.measure(ra[t],dec[t],masks,maps,np.ones(len(t),bool))
    np.testing.assert_allclose(m,a,atol=1.e-8,rtol=0.)
    np.testing.assert_allclose(q,b,atol=1.e-8,rtol=0.)
    return dict(area=name,n=len(t),offsets=(j[t]!=0).sum(),min_dec=dec[t].min(),max_dec=dec[t].max(),
                max_map=abs(m-a).max(),max_ratio=abs(q-b).max())


def run(rebuild=False):
    if rebuild:
        for name in s.b.b.AREAS:
            equal('shell',name,s.collect(name),s.build(name,s.b.collect(name)))
    else:
        s.o.pr.check_inputs(s.b.b.b.LAYERS+s.d.MAPS)
        with ExitStack() as stack:
            masks,maps=s.im.images(stack)
            rows=[audit(name,masks,maps) for name in s.b.b.AREAS]
        s.write('audit',rows)
        print(rows,flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('arguments')
    run('--rebuild' in sys.argv)
