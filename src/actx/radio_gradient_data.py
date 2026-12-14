"""Z76. The full NVSS–SUMSS overlap, preserving footprint and survey identifiers."""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from . import radio_fainter as f
from .compact import signature,write_csv
from .radio_inputs import path as raw

d=f.d
b,o,pr=d.b,d.o,d.pr
FILES=b.h.p.rp.files
PATH=d.BASE/'radio_overlap.npz'
EXTRA={'nvss':['major_axis','minor_axis','position_angle','residual_code','field_name',
                'x_pixel','y_pixel','pol_flux','pol_flux_error','pol_angle','pol_angle_error'],
       'sumss':['flux_36_cm','flux_36_cm_error','fit_major_axis','fit_minor_axis',
                'fit_position_angle','mosaic_name','number_mosaics','x_pixel','y_pixel']}
TEXT=['residual_code','field_name','mosaic_name']


def write(key,records):
    write_csv(o.ROOT/'results'/('radio_gradient_'+key+'.csv'),pd.DataFrame(records))


def extra(stream,j,requested,text=TEXT):
    """Choose rows in file order and restore the caller's order. No repeated IDs."""
    if j.ndim!=1 or len(j)==0 or j.min()<0 or len(np.unique(j))!=len(j):
        raise ValueError('unique public rows required')
    fields=[]
    for l in stream:
        if l.strip()==b'<DATA>':
            break
        if l.startswith(b'field['):
            fields.append(l.split(b']',1)[0][6:].decode('ascii'))
    if not fields or len(set(fields))!=len(fields):
        raise ValueError('header')
    columns=[fields.index(k) for k in requested]
    order=j.argsort()
    index=j[order]
    records=[]
    n=0
    for i,line in enumerate(stream):
        if line.strip()==b'<END>':
            break
        if n<len(j) and i==index[n]:
            v=line.rstrip(b'\r\n').split(b'|')
            if len(v)!=len(fields)+1 or v[-1]:
                raise ValueError('catalog columns')
            records.append([v[l].strip().decode('ascii') for l in columns])
            n+=1
    else:
        raise ValueError('end marker')
    if n!=len(j):
        raise ValueError('missing row')
    reverse=np.argsort(order)
    result={}
    for k,group in zip(requested,zip(*records,strict=True),strict=True):
        v=np.array(group) if k in text else np.array([u or 'nan' for u in group],float)
        result[k]=v[reverse]
    return result


def metadata(tag,cat,index):
    flux='flux_20_cm' if tag=='nvss' else 'int_flux_36_cm'
    with gzip.open(raw(tag),'rb') as inp:
        extra_cols=extra(inp,index,['ra','dec',flux,*EXTRA[tag]])
    for key,name in [('ra','ra'),('dec','dec'),(flux,'flux')]:
        np.testing.assert_equal(extra_cols.pop(key),cat[name][index])
    return extra_cols


def strip(v,area):
    tag='n' if area=='north' else 's'
    lo,hi=d.LIMITS[area]
    dec=v[tag+'_dec']
    return (dec>=lo)&(dec<hi)


def near(v):
    return np.minimum(v['n_near'],v['s_near'])


def sample(v,band='original',radius=15.,isolate=90.):
    fn={'original':d.flux,'faint':f.flux}[band]
    return fn(v['n_flux'],v['s_flux'])&(v['sep']<=radius)&(near(v)>isolate)


def previous():
    return {area:d.collect(area)[0] for area in d.AREAS}


def align(v,prior):
    """Only use the Z74 footprint membership flag, never a source-mask outcome."""
    used=np.zeros(len(v['sep']),bool)
    for area,g in prior.items():
        tag='n' if area=='north' else 's'
        key=tag+'_row'
        i=strip(v,area)&np.isin(v[key],g[key])
        if np.any(used&i):
            raise ValueError('strips overlap')
        used|=i
    return used


def verify(v,prior):
    n=len(v['sep'])
    if (any(x.shape!=(n,) for x in v.values()) or np.any(v['sep']>30.) or
          len(np.unique(v['n_row']))!=n or len(np.unique(v['s_row']))!=n):
        raise ValueError('overlap integrity')
    np.testing.assert_equal(v['original'],align(v,prior))
    for area,g in prior.items():
        tag='n' if area=='north' else 's'
        matched=strip(v,area)&v['original']
        if np.any(abs(v[tag+'_lat'][matched])<=20.):
            raise ValueError('geography')
        for band in ['faint','original']:
            good=matched&sample(v,band)
            j=f.selected(g,band,'main')
            j=j[np.argsort(g['n_row'][j])]
            for key in ['n_row','s_row','n_flux','s_flux','n_compact','s_compact']:
                np.testing.assert_equal(v[key][good],g[key][j])
            np.testing.assert_allclose(near(v)[good],g['near'][j],atol=1.e-7)
            np.testing.assert_allclose(v['sep'][good],g['sep'][j],atol=1.e-7)
    p=v['s_flux_36_cm']
    relevant=sample(v)|sample(v,'faint')
    if not (np.isfinite(p[relevant])&(p[relevant]>0.)).all():
        raise ValueError('SUMSS peak')


def build(prior):
    # This margin exceeds 30 arcsec at the two declination edges.
    a,c=b.h.catalog('north'),b.h.catalog('south')
    z=a[1]
    i=np.flatnonzero((z['dec']>=-40.05)&(z['dec']< -29.95))
    j,r,back,_=d.match(i,a,c,0.)
    select=(r<=30.)&back
    i,j=i[select],j[select]
    result=dict(sep=r[select])
    for tag,(tree,cat),index in [('nvss',a,i),('sumss',c,j)]:
        prefix=tag[0]+'_'
        ra,dec=cat['ra'][index],cat['dec'][index]
        u=tree.query(o.rb.xyz(ra,dec),k=2,workers=3)[0]
        np.testing.assert_allclose(u[:,0],0.,atol=1.e-12)
        result[prefix+'row']=index.astype(np.int32)
        result[prefix+'lat']=o.SkyCoord(ra,dec,unit='deg').galactic.b.deg
        result[prefix+'near']=d.arcsec(u[:,1])
        for key,val in cat.items():
            result[prefix+key]=val[index]
        for key,val in metadata(tag,cat,index).items():
            result[prefix+key]=val
    result['original']=align(result,prior)
    v=result
    check=abs(o.geo.vector(v['n_ra'],v['n_dec'],v['s_ra'],v['s_dec']))*60.
    np.testing.assert_allclose(v['sep'],check,atol=1.e-7,rtol=0.)
    verify(result,prior)
    return result


def collect(read_only=True,rebuild=False):
    if read_only and not PATH.exists():
        raise ValueError('run radio_gradient_data')
    modules=[d,f,b,b.h,b.h.p.rp,FILES,o,o.rb,o.geo]
    key=signature(Path(__file__),*[Path(m.__file__) for m in modules],FILES.FILES,
                  *[d.path(area) for area in d.AREAS])
    u=previous()
    v=pr.cached(PATH,key,lambda:build(u))
    if rebuild:
        d.d.audit.equal('radio','overlap',v,build(u))
    verify(v,u)
    return v


def run(rebuild=False):
    v=collect(False,rebuild)
    rows=[]
    for area in d.AREAS:
        tag='n' if area=='north' else 's'
        lat=abs(v[tag+'_lat'])
        for band in ['original','faint']:
            g=strip(v,area)&sample(v,band)
            w=g&(lat>20.)
            rows.append(dict(area=area,band=band,reciprocal=len(v['sep']),both=g.sum(),
               high=w.sum(),inside=(g&v['original']).sum(),outside=(w&~v['original']).sum(),
               lower=(g&(lat>12.)&(lat<=20.)).sum(),
               nvss=len(np.unique(v['n_field_name'][g])),
               sumss=len(np.unique(v['s_mosaic_name'][g])),bytes=PATH.stat().st_size))
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    if not rebuild:
        write('flow',rows)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in [[],['--rebuild']]:
        raise SystemExit('optional --rebuild only')
    run(bool(sys.argv[1:]))
