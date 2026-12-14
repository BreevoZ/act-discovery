"""Z92. Signed compact ACT aperture checkpoint at two-epoch ASKAP positions."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy import units as unit
from scipy.spatial import cKDTree
from . import racs_increment_sample as b,radio_direct_data as d,radio_uniform_audit as audit
from .compact import signature,write_csv

u=b.u
s,a,o=u.s,u.a,u.o
pr=a.pr
PATH=b.d.BASE/'epoch_apertures.npz'
MAPS=d.d.MAPS
RADII=d.d.RADII


def write(key,rows):
    write_csv(o.ROOT/'results'/('racs_survivor_'+key+'.csv'),pd.DataFrame(rows))


def eligible(f):
    ok=f&2>0
    return ok[:,0]&(ok[:,5:9].sum(axis=1)>=2)


def observations():
    v,z=a.collect()
    r=u.radio(v)
    loc=np.searchsorted(z['index'],r.index)
    np.testing.assert_array_equal(z['index'][loc],r.index)
    f=z['flags'][loc]
    mask=eligible(f)
    w=b.radio(v,r)[mask].reset_index(drop=True)
    ra,dec=r.ra[mask],r.dec[mask]
    np.testing.assert_allclose(ra,directions(w)[0],atol=1.e-11,rtol=0.)
    np.testing.assert_allclose(dec,directions(w)[1],atol=1.e-11,rtol=0.)
    np.testing.assert_array_equal(w.r1,z['first'][loc][mask])
    np.testing.assert_array_equal(w.r2,z['second'][loc][mask])
    if len(w)!=10090:
        raise ValueError('changed Z85 support')
    w['peak_ratio']=v['pk'][r.index[mask]]
    return w,f[mask],ra,dec


def directions(w):
    return a.positions(dict(ra=w.ra.values,dec=w.dec.values),np.arange(len(w)))


def nearest(ra,dec,cat):
    tree=cKDTree(o.rb.xyz(cat.ra,cat.dec))
    chord,j=tree.query(o.rb.xyz(ra,dec),workers=3)
    ang=abs(o.geo.vector(ra,dec,cat.ra[j],cat.dec[j]))
    np.testing.assert_allclose(ang,2.*np.arcsin(chord*.5)/o.geo.ARCMIN,atol=1.e-8)
    return ang


def direct(w,flags,ra,dec,field,rounding):
    # Direct audit includes the strongest radio changes and the clearance boundary.
    rng=np.random.default_rng(920117)
    candidates=[np.ones(len(w),bool),w.F.values>=80.,abs(w.D.values)>.20,
                 ~d.clear(flags[:,0]),(d.clear(flags[:,0])&~d.clear(flags[:,0],1))]
    sample=np.unique(np.r_[np.argsort(abs(w.dec.values+40.))[:10],
          np.argsort(abs(w.ra.values-180.))[:12],
          np.concatenate([rng.choice(np.flatnonzero(x),min(x.sum(),27),replace=False) for x in candidates])])
    fixed=SkyCoord(w.ra.values[sample],w.dec.values[sample],unit='deg')
    step=fixed[:,None,None].directional_offset_by(np.array([270.,0.,90.,180.])*unit.deg,
                   np.array([12.,24.])[None,:,None]*unit.arcmin)
    grid=SkyCoord(np.c_[fixed.ra.deg,step.ra.deg.reshape(-1,8)],
                  np.c_[fixed.dec.deg,step.dec.deg.reshape(-1,8)],unit='deg')
    err=grid.separation(SkyCoord(ra[sample],dec[sample],unit='deg')).arcsec.max()
    if err>1.e-7:
        raise ArithmeticError('spherical directions')
    with ExitStack() as stack:
        masks,maps=d.d.im.images(stack)
        direct=a.direct(grid.ravel(),masks).reshape(grid.shape)
        np.testing.assert_array_equal(direct,flags[sample])
        valid=d.clear(direct)
        loc=grid[valid]
        sub=field[sample][valid]
        largest=np.zeros_like(rounding)
        for start in range(0,len(loc),48):
            q=loc[start:start+48]
            y=audit.pixels(q.ra.deg,q.dec.deg,masks,maps)
            delta=abs(y[...,0]-y[...,1]-sub[start:start+48])
            largest=np.maximum(largest,delta.max(axis=0))
    if np.any(largest>rounding+1.e-9):
        raise ArithmeticError('FITS aperture discrepancy')
    return np.array([len(sample),grid.size,len(loc)]),np.array(err),largest


def build(w,flags,ra,dec):
    pr.check_inputs(a.e.FILES+MAPS)
    valid=d.clear(flags)
    y,rounding=d.field('RACS',ra,dec,valid)
    n,err,check=direct(w,flags,ra,dec,y,rounding)
    x,act=d.cl.clusters()
    return dict(r1=w.r1.values,r2=w.r2.values,flags=flags,field=y,rounding=rounding,
           checked=n,error=err,check=check,cluster=nearest(ra[:,0],dec[:,0],act),
           xray=nearest(ra[:,0],dec[:,0],x))


def version():
    mods=[b,u,s,d,d.d,d.h,d.d.im,d.d.im.x,d.cl,d.cl.catalog,audit,o.geo,o.rb]
    return signature(Path(__file__),*[Path(x.__file__) for x in mods],a.version(),
                pr.DATA/'sources.json',pr.DATA/'checksums.json')


def validate(w,f,z):
    np.testing.assert_array_equal(f,z['flags'])
    np.testing.assert_array_equal(w.r1,z['r1'])
    np.testing.assert_array_equal(w.r2,z['r2'])
    valid=d.clear(f)
    y=z['field']
    if (y.shape!=(len(w),9,len(MAPS),len(RADII)) or np.any(y[~valid]!=0.) or
        not np.isfinite(y).all() or not eligible(f).all() or not np.isfinite(z['cluster']+z['xray']).all()):
        raise ValueError('map checkpoint')
    for j in range(2):
        if np.any(d.clear(f,j+1)&~d.clear(f,j)):
            raise ValueError('mask nesting')


def collect(allow=False,rebuild=False):
    w,f,ra,dec=observations()
    if not allow and not PATH.exists():
        raise ValueError('run racs_survivor_data')
    z=pr.cached(PATH,version(),lambda:build(w,f,ra,dec))
    validate(w,f,z)
    if rebuild:
        fresh=build(w,f,ra,dec)
        if list(z)!=list(fresh):
            raise ValueError('checkpoint fields')
        for k in z:
            np.testing.assert_array_equal(z[k],fresh[k])
        print('raw reconstruction',signature(*fresh.values()),flush=True)
    return w,z


def run(rebuild=False):
    w,z=collect(True,rebuild)
    if rebuild:
        return
    rows=[]
    n,slots,clear=z['checked']
    for i,name in enumerate(MAPS):
        for j,r in enumerate(RADII):
            rows.append(dict(layer=name,radius=r,original=len(w),checked=n,positions=slots,
                     valid=clear,eligible=d.clear(z['flags']).sum(),bytes=PATH.stat().st_size,
                     sky_error=z['error'].item(),rounding=z['rounding'][i,j],
                     discrepancy=z['check'][i,j]))
    write('precision',rows)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('arguments')
    run('--rebuild' in sys.argv)
