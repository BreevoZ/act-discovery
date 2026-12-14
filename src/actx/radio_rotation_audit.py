"""Z62b. Independent angular, catalog, veto, mask and native aperture checks."""
from contextlib import ExitStack
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from . import radio_rotation_data as r,radio_aperture_audit as audit
from .microwave_center_rebuild import equal

o,p,d=r.o,audit.p,r.d


def reference(tab):
    x=SkyCoord(tab.ra.values,tab.dec.values,unit='deg')
    center=SkyCoord(tab.cra.values,tab.cdec.values,unit='deg')
    target=center[:,None].directional_offset_by(center.position_angle(x)[:,None]+
                   (11.25+np.arange(16)*22.5)*u.deg,x.separation(center)[:,None])
    dist=target.ravel().separation(SkyCoord(*r.rotate(tab),unit='deg')).arcsec
    if dist.max()>1.e-7:
        raise ValueError('rotation')
    return target.ravel(),dist.max()


def verify_nearest(t):
    for name,c in zip(['X','ACT'],r.c.clusters(),strict=True):
        q=t[t.catalog==name]
        check=p.scan(q.ra.values,q.dec.values,c.ra,c.dec,10.01)
        for k,(idx,dist) in enumerate(check):
            if idx[dist.argmin()]!=q.center.values[k]:
                raise ValueError('nearest center')


def valid(coords,masks):
    ra,dec=coords.ra.deg,coords.dec.deg
    ok=(dec>=-34.5)&(dec<23.)&(abs(coords.galactic.b.deg)>20.)
    for j,(name,image) in enumerate(zip(r.b.LAYERS,masks,strict=True)):
        w=WCS(fits.getheader(o.raw(name)))
        radius=16. if j==0 else 3.7
        y0=w.world_to_pixel_values(ra,dec)[1]
        ok&=(y0>=2.*radius)&(y0<=image.shape[0]-1.-2.*radius)
        subset=np.flatnonzero(ok)
        for k in range(0,len(subset),80):
            v=subset[k:k+80]
            bad=p.direct(ra[v],dec[v],image,w,radius,cover=j==0)[1]
            ok[v[bad]]=False
    return ok


def run(rebuild=False):
    q,s=d.selected()
    t=r.anchors(q,s)
    data=r.collect(t)
    if rebuild:
        equal('rotation','all',data,r.build(t))
        return
    o.pr.check_inputs(r.b.LAYERS+d.MAPS)
    rng=np.random.default_rng(56180)
    n=data['valid'].sum(axis=1)
    masks=[t.catalog.values=='X',t.catalog.values=='ACT',t.r.values<2.1,n==16,n<8]
    idx=np.unique(np.r_[np.concatenate([rng.choice(np.flatnonzero(k),24,replace=False) for k in masks]),
              np.argsort(abs(t.ra.values-180.))[:16]])
    tab=t.iloc[idx]
    verify_nearest(tab)
    target,err=reference(tab)
    with ExitStack() as stack:
        images,maps=d.im.images(stack)
        keep=valid(target,images)
        np.testing.assert_equal(keep,data['valid'][idx].ravel())
        ra,dec=target.ra.deg[keep],target.dec.deg[keep]
        v=audit.pixels(ra,dec,images,maps)
    field=data['field'][idx].reshape(-1,4,3)[keep]
    residual=abs(v[...,0]-v[...,1]-field)
    if not (residual<=data['rounding']+1.e-9).all():
        raise ArithmeticError('aperture check')
    cat=r.p.raw()
    values=p.scan(ra,dec,cat['ra'],cat['dec'],3.4)
    bits=np.zeros(len(ra),int)
    for k,(_,dist) in enumerate(values):
        found=dist[dist<=d.EDGE[-1]]
        which=np.unique(np.searchsorted(d.EDGE,found))
        bits[k]=np.sum(1<<which)
    np.testing.assert_equal(data['bits'][idx].ravel()[keep],bits)
    rows=[dict(anchors=len(idx),directions=len(keep),usable=keep.sum(),error_arcsec=err,
               max_error=residual.max(),y_max=residual[:,0].max(),with_radio=(bits>0).sum())]
    r.write('audit',rows)
    print(rows,flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('arguments')
    run('--rebuild' in sys.argv)
