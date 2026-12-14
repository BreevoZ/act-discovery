"""Z65. Direct WCS, source-list, coverage and control-geometry validation."""
from contextlib import ExitStack
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from . import radio_direct_data as b,radio_uniform_audit as s
from .microwave_center_rebuild import equal
from .radio_random_data import LAYERS

o,d,p=b.o,b.d,s.p


def flags(name,coords,images):
    ra,dec=coords.ra.deg,coords.dec.deg
    low,high=b.b.BOUNDS[b.b.AREAS.index(name)]
    value=((dec>=low)&(dec<high)&(abs(coords.galactic.b.deg)>20.)).astype(int)
    for j,(layer,image) in enumerate(zip(LAYERS,images,strict=True)):
        w=WCS(fits.getheader(o.raw(layer)))
        for k,r in enumerate([16.] if j==0 else [3.7,6.,10.]):
            eligible=value>0 if j==0 else (value&2)>0
            y=w.world_to_pixel_values(ra,dec)[1]
            eligible&=(y>=2.*r)&(y<=image.shape[0]-1.-2.*r)
            idx=np.flatnonzero(eligible)
            for start in range(0,len(idx),40):
                i=idx[start:start+40]
                bad=p.direct(ra[i],dec[i],image,w,r,cover=j==0)[1]
                value[i[~bad]]+=2 if j==0 else 1<<(2+3*(j-1)+k)
    return value


def audit(name,data,masks,maps):
    q=b.h.catalog(name)[1]
    rng=np.random.default_rng(77482+b.b.AREAS.index(name))
    keep=b.geographic(name,q['ra'],q['dec'])
    idx=np.flatnonzero(keep)
    np.testing.assert_equal(idx[b.clear(data['before'])],data['source'])
    for k in ['ra','dec','flux','error','compact']:
        np.testing.assert_equal(q[k][data['source']],data[k])
    j=rng.choice(len(idx),500,replace=False)
    t=SkyCoord(q['ra'][idx[j]],q['dec'][idx[j]],unit='deg')
    np.testing.assert_equal(flags(name,t,masks),data['before'][j])
    ways=b.clear(data['channel']).sum(axis=1)
    samples=[data['flux']>50.,data['neighbor']<3.,data['cluster']<10.,ways<5,
             ~b.clear(data['channel'][:,0],1),ways==5]
    i=np.unique(np.concatenate([rng.choice(np.flatnonzero(f),36,replace=False) for f in samples]))
    x=SkyCoord(data['ra'][i],data['dec'][i],unit='deg')
    y=x[:,None].directional_offset_by([270,0,90,180]*u.deg,12.*u.arcmin)
    grid=SkyCoord(np.column_stack([x.ra.deg,y.ra.deg]),np.column_stack([x.dec.deg,y.dec.deg]),unit='deg')
    check=SkyCoord(*b.positions(x.ra.deg,x.dec.deg),unit='deg')
    err=grid.separation(check).arcsec.max()
    if err>1.e-7:
        raise ArithmeticError('control positions')
    status=flags(name,grid.ravel(),masks).reshape(grid.shape)
    np.testing.assert_equal(status,data['channel'][i])
    valid=b.clear(status)
    l=grid[valid]
    values=s.pixels(l.ra.deg,l.dec.deg,masks,maps)
    error=abs(values[...,0]-values[...,1]-data['field'][i][valid])
    if not np.all(error<=data['rounding']+1.e-9):
        raise ArithmeticError('map aperture mismatch')
    for z,(rows,dist) in enumerate(p.scan(x.ra.deg,x.dec.deg,q['ra'],q['dec'],6.01)):
        use=rows!=data['source'][i[z]]
        np.testing.assert_allclose(min(data['neighbor'][i[z]],6.01),dist[use].min(initial=6.01),
                                 atol=1.e-8,rtol=0.)
    return dict(area=name,original=len(j),components=len(x),positions=grid.size,
                eligible=len(l),error_arcsec=err,max_error=error.max())


def run(rebuild=False):
    with ExitStack() as stack:
        o.pr.check_inputs(LAYERS+d.MAPS)
        masks,maps=d.im.images(stack)
        rows=[]
        for name in b.b.AREAS:
            data=b.collect(name)
            if rebuild:
                equal('direct',name,data,b.build(name))
            else:
                rows.append(audit(name,data,masks,maps))
            del data
        if rows:
            b.write('audit',rows)
            print(rows,flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('arguments')
    run('--rebuild' in sys.argv)
