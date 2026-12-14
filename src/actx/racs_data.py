"""Z80. Symmetric sky matches to the independently selected RACS components."""
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import radio_gradient_data as g,racs_inputs as a
from .compact import signature,write_csv

d,o=g.d,g.o
TAGS={'sumss':'south','nvss':'north'}
SETS={'S1':('sumss',-40.,-30.),'S2':('sumss',-48.,-40.),'N':('nvss',-40.,-30.)}
BASE=d.BASE/'racs'


def write(key,rows):
    write_csv(o.ROOT/'results'/('racs_'+key+'.csv'),pd.DataFrame(rows))


@lru_cache(maxsize=1)
def reference():
    z=a.collect()
    if not z.gaussian_id.is_unique or z.isna().any().any():
        raise ValueError('reference identity or required metadata')
    tile=z.gaussian_id.str.rsplit('_',n=1).str[0]
    if not tile.str.startswith('RACS_').all():
        raise ValueError('ASKAP tile')
    fields=dict(id='id',flux='total_flux_gaussian',peak='peak_flux',major='maj_axis',
        minor='min_axis',pa='pa',noise='noise',n='n_gaus',ra='ra',dec='dec',
        radius='separation_tile_centre')
    v={k:z[col].values for k,col in fields.items()}
    v['tile']=pd.factorize(tile,sort=True)[0]
    v['single']=z.s_code.str.strip().values=='S'
    return cKDTree(o.rb.xyz(v['ra'],v['dec'])),v


def path(tag):
    if tag not in TAGS:
        raise ValueError('tag')
    return BASE/(tag+'.npz')


def fit_rows(v,tag,lo=None,hi=None):
    """A lower cut only for stored anchors. Both matching trees remain full."""
    if lo is None:
        lo=-48. if tag=='sumss' else -40.
    if hi is None:
        hi=-30.
    return np.flatnonzero((v['dec']>=lo)&(v['dec']<hi)&(v['flux']>=15.))


def join(idx,ref,other):
    """Store the denominator even if nearest, mutual or isolation cuts later fail."""
    tree,v=ref
    cat=other[1]
    j,r,mutual,near=d.match(idx,ref,other,0.)
    x=tree.query(o.rb.xyz(v['ra'][idx],v['dec'][idx]),k=2,workers=3)[0]
    np.testing.assert_allclose(x[:,0],0.,atol=1.e-12)
    z=dict(index=idx.astype('i4'),ref_id=v['id'][idx],sep=r,near=d.arcsec(x[:,1]),
           row=j.astype('i4'),back=mutual,p_near=near)
    z.update({'p_'+k:y[j] for k,y in cat.items()})
    return z


def direct(z,v,cat):
    i=z['index']
    u=v['ra'][i]
    dec=v['dec'][i]
    # Recheck nearest distances against all candidates in a complete Dec interval.
    idx=np.unique(np.r_[np.linspace(0,len(i)-1,36,dtype=int),
                  np.argsort(abs(z['sep']-10.))[:10],np.argsort(np.minimum(u,360.-u))[:10]])
    for k in idx:
        region=abs(cat['dec']-dec[k])<=z['sep'][k]/3600.+1.e-7
        sep=o.SkyCoord(u[k],dec[k],unit='deg').separation(
             o.SkyCoord(cat['ra'][region],cat['dec'][region],unit='deg')).arcsec
        np.testing.assert_allclose(sep.min(),z['sep'][k],rtol=0.,atol=1.e-7)


def build(tag,lo=None,hi=None):
    ref=reference()
    cat=g.b.h.catalog(TAGS[tag])
    v=ref[1]
    i=fit_rows(v,tag,lo,hi)
    z=join(i,ref,cat)
    direct(z,v,cat[1])
    u,j=np.unique(z['row'],return_inverse=True)
    aux=g.metadata(tag,cat[1],u)
    keys={'sumss':dict(peak='flux_36_cm',peakerr='flux_36_cm_error',major='fit_major_axis',
               minor='fit_minor_axis',pa='fit_position_angle',tile='mosaic_name'),
           'nvss':dict(major='major_axis',minor='minor_axis',pa='position_angle',tile='field_name')}
    for key,source in keys[tag].items():
        col=aux[source]
        z['p_'+key]=(np.unique(col,return_inverse=True)[1] if key=='tile' else col)[j]
    z['lat']=o.SkyCoord(v['ra'][i],v['dec'][i],unit='deg').galactic.b.deg
    return z


def version(tag):
    modules=[a,g,d,g.b.h,g.b.h.p.rp,g.FILES,o,o.rb,o.geo]
    return signature(Path(__file__),*[Path(k.__file__) for k in modules],
                     tag,a.PINS,g.FILES.FILES)


def validate(z,tag,lo=None,hi=None):
    v=reference()[1]
    i=fit_rows(v,tag,lo,hi)
    if any(y.shape!=i.shape for y in z.values()):
        raise ValueError('alignment')
    np.testing.assert_equal(z['index'],i)
    np.testing.assert_equal(z['ref_id'],v['id'][i])
    u=z['row'][z['back']]
    if len(u)!=len(np.unique(u)):
        raise ValueError('reciprocity')
    v={k:x[i] for k,x in v.items()}
    offset=o.geo.vector(v['ra'],v['dec'],z['p_ra'],z['p_dec'])*60.
    np.testing.assert_allclose(abs(offset),z['sep'],atol=1.e-7,rtol=0.)
    return dict(**z,**v,west=offset.real,north=offset.imag)


def collect(tag,read_only=True,rebuild=False):
    p=path(tag)
    if read_only and not p.exists():
        raise ValueError('run racs_data')
    # The original partner bytes are checked even on read-only reuse.
    g.FILES.validate(g.raw(tag),tag)
    z=g.pr.cached(p,version(tag),lambda:build(tag))
    if rebuild:
        fresh=build(tag)
        if list(fresh)!=list(z):
            raise ValueError('checkpoint keys')
        for k,x in z.items():
            np.testing.assert_equal(fresh[k],x)
        print(tag,'fresh match',signature(*z.values()),flush=True)
    return validate(z,tag)


def cuts(v,key):
    tag,lo,hi=SETS[key]
    return dict(area=(v['dec']>=lo)&(v['dec']<hi),high=abs(v['lat'])>20.,
        flux=(v['flux']>=40.)&(v['flux']<300.),gaussian=v['n']==1,
        isolated=v['near']>90.,close=v['sep']<=10.,reciprocal=v['back'],
        partner_isolated=v['p_near']>90.,positive=v['p_flux']>0.)


def primary(v,key):
    return np.flatnonzero(np.logical_and.reduce(list(cuts(v,key).values())))


def run(rebuild=False):
    rows=[]
    for tag in TAGS:
        v=collect(tag,False,rebuild)
        for key,(name,lo,hi) in SETS.items():
            if name!=tag:
                continue
            select=np.ones(len(v['ra']),bool)
            record=dict(sample=key,bytes=path(tag).stat().st_size)
            for label,mask in cuts(v,key).items():
                select&=mask
                record[label]=select.sum()
            np.testing.assert_equal(np.flatnonzero(select),primary(v,key))
            rows.append(record)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    if not rebuild:
        write('flow',rows)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in [[],['--rebuild']]:
        raise SystemExit('optional --rebuild only')
    run(bool(sys.argv[1:]))
