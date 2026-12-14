"""Z74. Reciprocal NVSS and SUMSS matches linked to existing ACT records."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from . import radio_dilation_data as d
from .compact import write_csv,signature

o,b,r,pr=d.o,d.b,d.r,d.pr
AREAS=('south','north')
LIMITS={'south':(-39.5,-35.5),'north':(-34.5,-30.5)}
SHIFT=[0.,-.5,.5,-1.,1.]
RADII=[5.,10.,15.,20.,30.]
RATIO=np.log(1400./843.)
BASE=b.BASE.parent/'spectrum'


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_spectrum_'+key+'.csv'),pd.DataFrame(rows))


def path(area):
    return BASE/(area+'.v2.npz')


def arcsec(chord):
    return 7200.*np.rad2deg(np.arcsin(np.clip(chord*.5,0.,1.)))


def match(index,first,second,shift):
    """Rigid RA rotations permit forward and reverse queries on unchanged trees."""
    t1,z=first
    t2,w=second
    ra,dec=z['ra'][index],z['dec'][index]
    chord,j=t2.query(o.rb.xyz((ra+shift)%360.,dec),workers=3)
    dist,back=t1.query(o.rb.xyz((w['ra'][j]-shift)%360.,w['dec'][j]),workers=3)
    same=back==index
    np.testing.assert_allclose(chord[same],dist[same],atol=1.e-12)
    if len(np.unique(j[same]))!=same.sum():
        raise ValueError('not one-to-one')
    sep=arcsec(chord)
    neighbor=t2.query(o.rb.xyz(w['ra'][j],w['dec'][j]),k=2,workers=3)[0][:,1]
    return j,sep,same,arcsec(neighbor)


def check(index,z,j,w,sep):
    """Independent distances and exact nearest checks in declination slices."""
    a=SkyCoord(z['ra'][index],z['dec'][index],unit='deg')
    c=SkyCoord(w['ra'][j],w['dec'][j],unit='deg')
    err=abs(a.separation(c).arcsec-sep).max()
    if err>1.e-7:
        raise ArithmeticError('SkyCoord')
    rng=np.random.default_rng(7480)
    take=np.unique(np.r_[rng.choice(len(j),min(100,len(j)),replace=False),
                              np.argsort(abs(sep-15.))[:30],np.argsort(-sep)[:10]])
    for i in take:
        # All objects closer than the candidate necessarily pass this cut.
        k=np.flatnonzero(abs(w['dec']-z['dec'][index[i]])<=sep[i]/3600.+1.e-10)
        v=SkyCoord(w['ra'][k],w['dec'][k],unit='deg')
        np.testing.assert_allclose(a[i].separation(v).arcsec.min(),sep[i],atol=1.e-7,rtol=0.)
    return err,len(take),a.galactic.b.deg


def flux(f,g):
    """f denotes the NVSS value wherever the anchor is located."""
    return (f>=30.)&(f<300.)&(g>=20.)&(g<500.)


def alpha(f,g):
    if (np.any(f<=0.) or np.any(g<=0.) or not np.isfinite(f+g).all()):
        raise ValueError('flux')
    return np.log(f/g)/RATIO


def classify(f,g,near,sep,reciprocal,radius=15.,isolate=90.):
    return flux(f,g)&(near>isolate)&(sep<=radius)&reciprocal


def order(area,z,w):
    if area not in AREAS:
        raise ValueError('strip')
    return (z,w) if area=='north' else (w,z)


def anchors(area,cat,raw,old):
    full=np.flatnonzero(b.geographic(area,cat['ra'],cat['dec']))
    np.testing.assert_equal(raw['all_flux'],cat['flux'][full])
    np.testing.assert_equal(full[b.clear(raw['before'])],raw['source'])
    j=d.indices(raw)
    np.testing.assert_equal(raw['before'][j],old['center'])
    dec=cat['dec'][full[j]]
    lo,hi=LIMITS[area]
    ids=np.flatnonzero((dec>=lo)&(dec<hi))
    index=full[j[ids]]
    np.testing.assert_equal(cat['flux'][index],old['flux'][ids])
    return ids,index


def build(area,tables,raw,old):
    first=tables[area]
    second=tables['north' if area=='south' else 'south']
    z,w=first[1],second[1]
    ids,index=anchors(area,z,raw,old)
    near,cluster=b.separations(index,z,first[0])
    np.testing.assert_equal((near>3.)&(cluster>10.),old['stable'][ids]>0)
    null=[]
    for shift in SHIFT:
        j,sep,rec,next_to=match(index,first,second,shift)
        f,g=order(area,z['flux'][index],w['flux'][j])
        distance=np.minimum(near*60.,next_to)
        for radius in RADII:
            a=classify(f,g,distance,sep,rec,radius)
            null.append([shift,radius,len(ids),np.sum(sep<=radius),np.sum((sep<=radius)&rec),
                        a.sum(),np.sum(alpha(f[a],g[a])>=-.5)])
        if shift==0.:
            err,tested,lat=check(index,z,j,w,sep)
            main=dict(site=ids.astype(np.int32),ra=z['ra'][index],dec=z['dec'][index],
                      lat=lat,cluster=cluster,near=distance,sep=sep,mutual=rec,
                      audit=np.array([err,tested]))
            for k in ['row','flux','error','compact']:
                v=index if k=='row' else z[k][index]
                u=j if k=='row' else w[k][j]
                main['n_'+k],main['s_'+k]=order(area,v,u)
    return dict(**main,rotations=np.array(null))


def collect(area,read_only=True,tables=None,rebuild=False):
    if read_only and not path(area).exists():
        raise ValueError('run radio_spectrum_data')
    raw,old=b.collect(area),d.collect(area)
    modules=[d,b,b.h,b.h.p.rp,b.cl,b.cl.catalog,o,o.rb,o.geo]
    key=signature(Path(__file__),*[Path(m.__file__) for m in modules],
           b.h.p.rp.files.FILES,area,b.path(area),d.path(area))
    def create():
        if tables is None:
            raise ValueError('verified radio tables required')
        return build(area,tables,raw,old)
    v=pr.cached(path(area),key,create)
    if rebuild:
        d.audit.equal('spectrum',area,v,create())
    i=v['site']
    pre={k:old[k][i] for k in ['flags','center']}
    ix='n_' if area=='north' else 's_'
    np.testing.assert_equal(v[ix+'flux'],old['flux'][i])
    reuse=b.clear(pre['center'])
    pos=np.full(len(i),-1,dtype=int)
    row=v[ix+'row'][reuse]
    u=np.searchsorted(raw['source'],row)
    pos[reuse]=u
    np.testing.assert_equal(raw['source'][u],row)
    np.testing.assert_equal(pre['flags'][reuse,0],raw['channel'][u,1:])
    for tag in ['ra','dec','flux','error','compact']:
        ref=v[tag if tag in ['ra','dec'] else ix+tag][reuse]
        np.testing.assert_equal(raw[tag][u],ref)
    lo,hi=LIMITS[area]
    if not ((v['dec']>=lo)&(v['dec']<hi)&(abs(v['lat'])>20.)&
          (pre['center']&2>0)&(v['near']>=0.)&(v['sep']>=0.)).all():
        raise ValueError('sample')
    z=dict(**v,**pre,pos=pos)
    n=select(z).sum()
    np.testing.assert_equal(v['rotations'][2,5],n)
    return z,raw


def select(z,radius=15.,isolate=90.):
    return classify(z['n_flux'],z['s_flux'],z['near'],z['sep'],z['mutual'],radius,isolate)


def slope(z,i):
    f,g=z['n_flux'][i],z['s_flux'][i]
    errors=np.hypot(z['n_error'][i]/f,z['s_error'][i]/g)/RATIO
    return alpha(f,g),errors


def run(rebuild=False):
    needs=rebuild or any(not path(area).exists() for area in AREAS)
    tables={area:b.h.catalog(area) for area in AREAS} if needs else None
    out={k:[] for k in ['rotations','flow','audit']}
    for area in AREAS:
        z,raw=collect(area,False,tables,rebuild)
        for delta,radius,n,any_,both,count,flat in z['rotations']:
            out['rotations'].append(dict(area=area,shift=delta,radius=radius,n=n,near=any_,
                                      reciprocal=both,selected=count,flat=flat))
        f,g=z['n_flux'],z['s_flux']
        a=z['sep']<=15.
        good=a&z['mutual']
        isolated=good&(z['near']>90.)
        take=select(z)
        y,e=slope(z,take)
        j=take&(z['pos']>=0)
        keep=r.a.selection(raw)[0]
        np.testing.assert_equal(isolated&flux(f,g),take)
        out['flow'].append(dict(area=area,anchors=len(a),near=a.sum(),mutual=good.sum(),
              isolated=isolated.sum(),both_flux=(good&flux(f,g)).sum(),main=take.sum(),
              flat=(y>=-.5).sum(),flat_fraction=(y>=-.5).mean(),median=np.median(y),
              low=np.quantile(y,.1),high=np.quantile(y,.9),median_error=np.nanmedian(e),
              missing_error=np.sum(~np.isfinite(e)),ambiguous=np.sum(abs(y+.5)<e),
              compact=np.sum(take&(z['n_compact']>0.)&(z['s_compact']>0.)),
              S=np.sum(take&(z['center']&4>0)),clear=j.sum(),paired=keep[z['pos'][j]].sum()))
        out['audit'].append(dict(area=area,n=len(a),error_arcsec=z['audit'][0],
              brute=z['audit'][1],matched_median=np.median(z['sep'][take]),
              matched_q90=np.quantile(z['sep'][take],.9),bytes=path(area).stat().st_size))
    for name,rows in out.items():
        print(pd.DataFrame(rows).to_string(index=False),flush=True)
        if not rebuild:
            write(name,rows)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in [[],['--rebuild']]:
        raise SystemExit('optional --rebuild only')
    run(bool(sys.argv[1:]))
