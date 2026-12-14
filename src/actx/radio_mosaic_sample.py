"""Z77. Radio survey geometry for boundary tests and within-mosaic profiles."""
from dataclasses import dataclass
import re
import numpy as np
import pandas as pd
from . import radio_gradient as r
from .compact import write_csv

g,d,s,q=r.g,r.d,r.s,r.q
PAIRS=[-38,-36,-34,-32]
SURVEY=[-46,-44,-42,-40,*PAIRS]
AREAS=['overlap','sumss']


def write(key,records):
    write_csv(g.o.ROOT/'results'/('radio_mosaic_'+key+'.csv'),pd.DataFrame(records))


def image(names):
    """Both field conventions encode the mosaic center in J2000 degrees."""
    out={}
    for name in np.unique(names):
        match=re.fullmatch('[CJ]([0-9]{2})([0-9]{2})M([0-9]{2})',str(name))
        if not match:
            raise ValueError('unknown image coordinate '+name)
        hour,minute,deg=map(int,match.groups())
        if hour>=24 or minute>=60 or deg>=90:
            raise ValueError('image angle')
        out[name]=(15.*hour+minute/4.,-deg)
    return np.array([out[k] for k in names]).T


def singles():
    """Full-survey neighbors and metadata for the southern extension."""
    tree,cat=g.b.h.catalog('south')
    use=np.flatnonzero((cat['dec']>=-48.)&(cat['dec']< -30.))
    ra,dec=cat['ra'][use],cat['dec'][use]
    v={'s_'+k:y[use] for k,y in cat.items()}
    v['s_lat']=g.o.SkyCoord(ra,dec,unit='deg').galactic.b.deg
    sep=tree.query(g.o.rb.xyz(ra,dec),k=2,workers=3)[0]
    np.testing.assert_allclose(sep[:,0],0.,atol=1.e-12)
    v['s_near']=d.arcsec(sep[:,1])
    v.update({'s_'+k:y for k,y in g.metadata('sumss',cat,use).items()})
    return v


@dataclass
class Data:
    i: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    flux: np.ndarray
    edges: np.ndarray
    tile: np.ndarray
    row: np.ndarray
    y: np.ndarray
    names: list


def select(v,area,case):
    p=v['s_flux_36_cm']
    if area=='sumss':
        mask=(v['s_near']>90.)&(abs(v['s_lat'])>20.)&(p>=40.)&(p<300.)
        compact=v['s_compact']>0.
        bright=p>=80.
        f=p
        edges=np.array([40.,55.,80.,120.,170.,220.,300.])
        tag='s_'
    elif area=='overlap':
        faint=case=='faint'
        mask=g.sample(v,'faint' if faint else 'original')&(abs(v['n_lat'])>20.)
        mask&=(v['n_dec']>=-40.)&(v['n_dec']< -30.)
        compact=v['s_compact']*v['n_compact']>0.
        f=v['n_flux']
        bright=f>=70.
        edges=r.f.EDGES if faint else s.EDGES
        tag='n_'
    else:
        raise ValueError('sample')
    if case in ['compact','core']:
        mask&=compact
    if case in ['bright','core']:
        mask&=bright
    if case=='single':
        mask&=v['s_number_mosaics']==1
    if case=='many':
        mask&=v['s_number_mosaics']>1
    i=np.flatnonzero(mask)
    return i,v[tag+'ra'][i],v[tag+'dec'][i],f[i],edges


def sample(v,area,case):
    i,ra,dec,f,edges=select(v,area,case)
    nominal=45./np.sin(np.deg2rad(abs(v['s_dec'][i])))
    major=v['s_fit_major_axis'][i]
    minor=v['s_fit_minor_axis'][i]
    peak=v['s_flux_36_cm'][i]
    total=v['s_flux'][i]
    err=v['s_flux_36_cm_error'][i]
    mosaic=v['s_mosaic_name'][i]
    u,row=image(mosaic)
    m=45./np.sin(np.deg2rad(abs(row)))
    # The angular field offsets are in tangent-plane degrees.
    origin=g.o.geo.vector(u,row,v['s_ra'][i],v['s_dec'][i])/60.
    vals=dict(mosaic=row/4.,size=d.alpha(total,peak),same=total==peak,
           below=total<peak,major=major/nominal,by_image=major/m,minor=minor/45.,
           rel_error=err/peak,compact=v['s_compact'][i],many=v['s_number_mosaics'][i]>1,
           beam_mode=abs(major-m)<.15,flux=f,west=origin.real,north=origin.imag,
           square=abs(origin)**2)
    if area=='overlap':
        ratio=d.alpha(f,total)
        vals.update(alpha=ratio,peak=d.alpha(f,peak),flat=ratio>=-.5,
                   field=image(v['n_field_name'][i])[1]/4.,n_compact=v['n_compact'][i],
                   sep=v['sep'][i])
    return Data(i,ra,dec,f,edges,mosaic,row,np.column_stack(list(vals.values())),list(vals))


def bins(z):
    group=np.searchsorted(z.edges,z.flux,side='right')-1
    if np.any((group<0)|(group>=len(z.edges)-1)):
        raise ValueError('flux edges')
    return s.region(z.ra)*len(z.edges)+group


def profile(z,area,case):
    out=[]
    for delta in np.unique(z.row):
        keep=z.row==delta
        vals=z.y[keep]
        ids,j=np.unique(s.region(z.ra[keep],6),return_inverse=True)
        count=np.bincount(j)
        n=keep.sum()
        leave=((vals.sum(axis=0)-q.grouped(vals,j,len(ids)))/(n-count)[:,None]
               if len(ids)>1 else np.full((1,vals.shape[1]),np.nan))
        for k,key in enumerate(z.names):
            out.append(dict(area=area,case=case,dec=delta,n=n,
                      images=len(np.unique(z.tile[keep])),term=key,
                      value=vals[:,k].mean(),median=np.median(vals[:,k]),
                      se=leave[:,k].std()*np.sqrt(len(ids)-1.)))
    return out
