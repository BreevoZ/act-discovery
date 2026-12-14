"""Z58. Validate the native geometry and recompute all four galaxy summaries in memory."""
import numpy as np
from astropy import units as uni
from astropy.coordinates import SkyCoord,angular_separation
from astropy.io import fits
from astropy.wcs import WCS
from . import companion_mask_outcomes as u
from .microwave_center_rebuild import equal

o=u.o


def positions(q):
    p=SkyCoord(q.ra.values,q.dec.values,unit='deg')
    # East of north. First direction is west, second is north-west.
    angle=(270.+45.*np.arange(8))*uni.deg
    shifted=p[:,None].directional_offset_by(angle,12.*uni.arcmin)
    ra=np.column_stack([p.ra.deg,shifted.ra.deg])
    dec=np.column_stack([p.dec.deg,shifted.dec.deg])
    for k in range(9):
        actual=SkyCoord(*u.positions(q,k),unit='deg')
        error=actual.separation(SkyCoord(ra[:,k],dec[:,k],unit='deg')).arcsec
        if error.max()>1.e-7:
            raise ArithmeticError('offset position')
    return ra,dec


def direct(ra,dec,image,wcs,radius,cover=False):
    """Enumerate every pixel center in a padded box using WCSLIB."""
    ny,nx=image.shape
    x,y=wcs.world_to_pixel_values(ra,dec)
    x,y=np.floor(x+.5).astype(int)%nx,np.floor(y+.5).astype(int)
    step=int(np.ceil(2.*radius/np.cos(np.deg2rad(abs(dec).max()+1.))))+2
    grid=np.arange(-step,step+1)
    left,up=np.meshgrid(grid,grid)
    a=x[:,None]+left.ravel()
    b=y[:,None]+up.ravel()
    if (b.min()<0 or b.max()>=ny) and not cover:
        raise ArithmeticError('aperture edge')
    ax,by=a%nx,np.clip(b,0,ny-1)
    r,d=wcs.pixel_to_world_values(ax,by)
    ang=np.rad2deg(angular_separation(*[np.deg2rad(v) for v in (ra[:,None],dec[:,None],r,d)]))*60.
    if not np.isfinite(ang).all():
        raise ValueError('failed WCS')
    if np.any((b!=by)&(ang<=radius)):
        raise ArithmeticError('cap truncation')
    loss=~(image[by,ax]>.99) if cover else image[by,ax]==129
    return image[y,x]==129,((ang<=radius)&loss).any(axis=1)


def masks(q,g):
    o.pr.check_inputs(['mask4','sources4','inpaint4'])
    ra,dec=positions(q)
    b=g['mask']
    rows=[]
    for j,name in enumerate(['mask4','sources4','inpaint4']):
        with fits.open(o.raw(name),do_not_scale_image_data=True,memmap=True) as hdul:
            img=hdul[0].data
            wcs=WCS(hdul[0].header)
            r,d=(ra[:,0],dec[:,0]) if j==0 else (ra.ravel(),dec.ravel())
            pix,loss=[np.concatenate(f) for f in zip(*(direct(r[k:k+100],d[k:k+100],img,
                 wcs,16. if j==0 else 3.7,j==0) for k in range(0,len(r),100)))]
            if j:
                np.testing.assert_equal(pix,(b.ravel()&(1<<(j-1)))!=0)
                np.testing.assert_equal(loss,(b.ravel()&(1<<(j+1)))!=0)
            elif loss.any():
                raise ValueError('bad footprint')
            rows.append(dict(check=name,positions=len(r),positive=loss.sum(),
                          center=pix.sum() if j else -1))
    return rows,ra,dec


def scan(ra,dec,r,d,radius):
    """Search sorted declination strips using independent angular separations."""
    order=np.argsort(d)
    y=d[order]
    lo,hi=np.searchsorted(y,[dec-radius/60.-1.e-9,dec+radius/60.+1.e-9])
    rows=[]
    for i,(a,b) in enumerate(zip(lo,hi)):
        j=order[a:b]
        theta=np.rad2deg(angular_separation(*[np.deg2rad(v) for v in
                              (ra[i],dec[i],r[j],d[j])]))*60.
        k=theta<=radius
        rows.append((j[k],theta[k]))
    return rows


def sources(ra,dec,ref):
    n=ra.size
    dist=np.full(n,u.MISS,int)
    for i,(j,r) in enumerate(scan(ra.ravel(),dec.ravel(),*ref[:2],1.)):
        if len(j):
            dist[i]=int(np.ceil(60000.*r.min()))
    return dist.reshape(ra.shape)


def optical(t,q,s):
    for i,(j,d) in enumerate(scan(q.ra.values,q.dec.values,t.ra.values,t.dec.values,7.)):
        keep=(j!=s['index'][i])&(d<7.)
        j,d=j[keep],d[keep]
        np.testing.assert_equal(s['inner'][i],np.histogram(d[d<4.],np.arange(5))[0])
        j,d=j[d>=4.],d[d>=4.]
        np.testing.assert_equal(s['hist'][i],np.histogram(d,np.linspace(4.,7.,7))[0])
        v=299792.458*abs(np.log((1.+t.z.values[j])/(1.+q.z.values[i])))
        np.testing.assert_allclose([d.min(),v.min()],[s['angle'][i],s['speed'][i]],rtol=0.,atol=2.e-9)
        if s['nclose'][i]!=(v<=1500.).sum():
            raise ValueError('velocity count')


def run(rebuild=False):
    t,d=o.collect()
    q,s=o.selected(t,d)
    g=u.collect(q)
    if rebuild:
        equal('optical','lrg',d,o.build(t))
        equal('mask','lrg',dict(mask=g['mask']),u.veto(q))
        for key in ('required','nvss'):
            fresh=u.identify(q,key)
            equal(key,'lrg',{k:g[k] for k in fresh},fresh)
        return
    rng=np.random.default_rng(413679)
    tags=[(g['mask'][:,0]&2)>0,g['nvss'][:,0]<=20000,g['required'][:,0]<=40000,
          g['required'][:,4]<=40000,np.ones(len(q),bool)]
    idx=np.unique(np.r_[np.argsort(abs(q.ra.values-180.))[:64],
                np.concatenate([rng.choice(np.flatnonzero(z),96,replace=False) for z in tags])])
    view=q.iloc[idx]
    optical(t,view,{k:v[idx] for k,v in s.items()})
    rows,ra,dec=masks(view,{k:v[idx] for k,v in g.items()})
    rows.append(dict(check='optical',positions=len(idx),positive=(s['speed'][idx]<=1500.).sum(),center=-1))
    for key in ('required','nvss'):
        ref=u.points(key)
        dist=sources(ra,dec,ref)
        np.testing.assert_equal(dist,g[key][idx])
        rows.append(dict(check=key,positions=ra.size,positive=(dist!=u.MISS).sum(),
                         center=(dist[:,0]!=u.MISS).sum()))
    o.write('audit',rows)
    print(rows,flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('use --rebuild or no arguments')
    run(len(sys.argv)==2)
