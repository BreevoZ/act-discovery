"""Cache small primary image and exposure cutouts per object. Keep all native pixels."""
import argparse
import json
import numpy as np
from astropy.io import fits
from .fetch import DERIVED
from .measure import read_sample
from .xray_data import MANIFEST,prefix,read,wcs
from .geometry import vector,ARCMIN
from .points import Points

CACHE=DERIVED/'cutouts'


def get_path(index):
    return CACHE/f'{index:04d}.npz'


def cut_tiles(available=False,replace=False):
    a=read_sample()
    m=json.loads(MANIFEST.read_text())
    pts=Points()
    CACHE.mkdir(exist_ok=True)
    n=0
    for tile,df in a.groupby(a.DETUID.str[:11]):
        keys=[prefix(tile,k).name for k in ('Image','ExposureMap')]
        if any(k not in m for k in keys):
            if available:
                continue
            raise OSError(f'Missing tile manifest {tile}')
        if not replace and all(get_path(i).exists() for i in df.index):
            n+=len(df)
            continue
        im,h=read(tile,'Image',df)
        exp,hx=read(tile,'ExposureMap',df)
        for field in ['CRVAL1','CRVAL2','CRPIX1','CRPIX2','CTYPE1','CTYPE2','CDELT1','CDELT2']:
            assert h[field]==hx[field],(tile,field,h[field],hx[field])
        assert im.shape==exp.shape and im.dtype.kind=='i'
        w=wcs(h)
        pix=h['CDELT2']*60
        assert h['CDELT1']==-h['CDELT2'] and h['CTYPE1']=='RA---SIN'
        for i,b in df.iterrows():
            x,y=w.world_to_pixel_values(b.RA_XFIT,b.DEC_XFIT)
            size=int(np.ceil(2.15*b.theta/pix))+2
            x0,y0=int(np.rint(x))-size,int(np.rint(y))-size
            x0,y0=max(0,x0),max(0,y0)
            region=np.s_[y0:int(np.rint(y))+size+1,x0:int(np.rint(x))+size+1]
            counts=im[region]
            assert counts.min()>=0 and counts.max()<65535
            sub=exp[region]
            assert np.isfinite(sub).all() and sub.min()>=0
            sources,cts,rate=pts.around(b.RA_XFIT,b.DEC_XFIT,2.25*b.theta+4.)
            subwcs=w.slice(region)
            # Primary astrometric frame comes from the official band images.
            outfile=get_path(i)
            tmp=outfile.with_suffix('.tmp.npz')
            np.savez(tmp,detuid=b.DETUID,counts=counts.astype(np.uint16),exp=sub.astype(np.float32),
                     wcs=subwcs.to_header().tostring(),point=sources,cts=cts,rate=rate,
                     image_hash=m[keys[0]]['sha256'],exposure_hash=m[keys[1]]['sha256'])
            tmp.replace(outfile)
            n+=1
        if n%50<len(df):
            print('Cutouts',n,flush=True)
    print(n,'cached of',len(a),flush=True)


def load(i,b):
    """Return counts, exposure, WCS, XFIT-relative point vectors in arcmin and mask radii."""
    with np.load(get_path(i),allow_pickle=False) as f:
        assert f['detuid'].item()==b.DETUID
        h=fits.Header.fromstring(f['wcs'].item(),sep='')
        radii=np.minimum(.75*np.maximum(1.,f['cts']/40)**.25,2.)
        return f['counts'],f['exp'],wcs(h),f['point'],radii


def coords(w,shape,ra,dec,theta):
    jj,ii=np.indices(shape)
    a,d=w.pixel_to_world_values(ii,jj)
    v=vector(ra,dec,a,d)/theta
    # Orthographic area relative to a pixel at tangent point. Include conversion
    # to the azimuthal equidistant plane of the object-centered filter.
    origin=w.wcs.crval
    dot=np.cos(abs(vector(*origin,a,d))*ARCMIN)
    pix=abs(np.linalg.det(w.pixel_scale_matrix))*(60/theta)**2
    area=pix/dot/np.sinc(abs(v)*theta*ARCMIN/np.pi)
    return v,area


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--available',action='store_true',help='Cache only tiles already acquired')
    p.add_argument('--replace',action='store_true')
    args=p.parse_args()
    cut_tiles(args.available,args.replace)
