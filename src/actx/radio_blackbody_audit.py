"""Z68. Validate the FITS range independently of the global row offset."""
from contextlib import ExitStack
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord,angular_separation
from astropy import units as u
from . import radio_blackbody_data as b
from .microwave_center_rebuild import equal


def independent(ra,dec,maps):
    w=WCS(fits.getheader(b.o.raw('tsznull')))
    header,belt=b.bb.belt()
    try:
        wb=WCS(header)
        cx,cy=wb.world_to_pixel_values(ra,dec)
        dv,du=np.mgrid[-15:16,-17:18]
        col=(np.floor(cx[:,None]+.5).astype(int)+du.ravel())%43200
        row=np.floor(cy[:,None]+.5).astype(int)+dv.ravel()
        lon,lat=wb.pixel_to_world_values(col,row)
        dist=np.rad2deg(angular_separation(*map(np.deg2rad,
                    [ra[:,None],dec[:,None],lon,lat])))*60.
        sel=dist<=5.5
        if np.any(sel&((abs(du.ravel())==17)|(abs(dv.ravel())==15))):
            raise ArithmeticError('audit rectangle')
        q,r=w.world_to_pixel_values(lon,lat)
        np.testing.assert_equal(np.rint(q).astype(int)%43200,col)
        np.testing.assert_allclose(r,row+5160.,atol=1.e-7,rtol=0.)
        full=np.rint(r).astype(int),col
        values=np.stack([belt[row,col].astype(float),maps[1][full].astype(float),
                        1.e6*maps[2][full].astype(float)],axis=1)
        areas=np.cos(np.deg2rad(lat))
        output=[]
        for l,h in b.s.RANGES+[(3.,4.)]:
            wt=areas*((l==0.)|(dist>l))*(dist<=h)
            output.append((values*wt[:,None,:]).sum(axis=2)/wt.sum(axis=1)[:,None])
        return np.stack(output,axis=-1),abs(r-row-5160.).max()
    finally:
        belt._mmap.close()


def audit():
    b.verify()
    data=b.b.collect('north')
    idx,sel=b.selection(data)
    i,j=np.nonzero(sel)
    x=SkyCoord(data['ra'][idx],data['dec'][idx],unit='deg')
    rng=np.random.default_rng(199272)
    v=np.unique(np.r_[rng.choice(len(i),320,replace=False),
                      np.argsort(abs(x.ra.deg[i]-180.))[:35],
                      np.argsort(x.dec.deg[i])[:35],np.argsort(x.dec.deg[i])[-35:]])
    on=j[v]==0
    center=x[i[v]]
    at=center.directional_offset_by(np.array([0,270,0,90,180])[j[v]]*u.deg,
                                    (~on)*12.*u.arcmin)
    ra,dec=b.b.positions(center.ra.deg,center.dec.deg)
    y=SkyCoord(ra[np.arange(len(v)),j[v]],dec[np.arange(len(v)),j[v]],unit='deg')
    np.testing.assert_allclose(at.separation(y).arcsec,0.,atol=1.e-7)
    with ExitStack() as stack:
        masks,maps,offset=b.images(stack)
        result=b.sample(y.ra.deg,y.dec.deg,masks,maps,offset)
        direct,delta=independent(at.ra.deg,at.dec.deg,maps)
    np.testing.assert_allclose(result,direct,rtol=0.,atol=1.e-8)
    rows=[dict(map=k,n=len(v),targets=on.sum(),max_pixel_error=delta,
               max_error=abs(direct[:,l]-result[:,l]).max())
          for l,k in enumerate(b.MAPS)]
    print(rows,flush=True)
    b.write('audit',rows)


if __name__=='__main__':
    import sys
    if not sys.argv[1:]:
        audit()
    elif sys.argv[1:]==['--rebuild']:
        equal('blackbody','belt',b.collect(),b.build(b.b.collect('north')))
    else:
        raise ValueError('arguments')
