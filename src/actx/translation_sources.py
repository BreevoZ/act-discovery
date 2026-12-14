"""Z39. Anchors selected before the source cuts and repeated tags on fixed detections."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from . import mask_translation as mt, coverage_extract as e

p,c,al=e.p,e.c,e.al
s,rc=e.p.survey,e.p.survey.rc
SHIFTS=len(mt.OFFSETS)
FIELDS=['matched','clean','other','xmatch','xother']
TAGS=['all']+list(mt.OFFSETS.astype(int))
CAPS=['full','west']


def assemble(h,base):
    """Read the same catalogs as Z31, preserving galaxies removed by its central veto."""
    rng=np.random.default_rng(s.SEED)
    labels=[]
    for key in s.pr.RANDOMS:
        with fits.open(s.pr.raw(key),memmap=True) as f:
            labels.append(s.split(f[1].header['NAXIS2'],rng))
    prior=c.vd.sample('lrg')
    blocks=np.unique(prior.block)
    np.testing.assert_array_equal(blocks,base['block'])
    sources=[]
    anchor=[]
    for part in ['real']+rc.PARTS:
        if part=='real':
            a=c.sources('lrg')
            a['list_id']=np.int8(0)
            keep=np.zeros(len(a),bool)
            k=np.searchsorted(a.id.values,prior.id.values)
            np.testing.assert_array_equal(a.id.values[k],prior.id.values)
            keep[k]=True
        else:
            a,_=rc.rows(part)
            keep=rc.mask(a,part)
            a['chi']=c.linear.radial()(a.z.values)
            a['list_id']=s.random_label(a,labels)
        a['previous']=keep
        a['block']=c.vd.cells(a)
        take=s.eligibility(a,h,blocks)
        anchor.append(a.loc[take,s.COLUMNS+['previous','block']].reset_index(drop=True))
        sources.append(a[s.SPECTRA].copy())
        del a,keep,take
    scale=s.factors(sources)
    tab=pd.concat(anchor,ignore_index=True)
    del anchor
    if not tab.id.is_unique or (tab.weight<=0.).any():
        raise ValueError('pre-veto inputs')
    info=pd.read_csv(c.OUT/'pair_field_catalog.csv')
    np.testing.assert_allclose(scale,info.scale.values,atol=1.e-12,rtol=2.e-11)
    n=np.zeros(3,int)
    for frame in [tab]+sources:
        ii=frame.list_id.values
        frame['q']=scale[ii]*frame.weight.values
        frame.drop(columns='weight',inplace=True)
        if frame is not tab:
            n+=np.bincount(ii,minlength=3)
    np.testing.assert_array_equal(n,info.survey.values)
    old=tab.loc[tab.previous]
    check=old.groupby(['block','list_id']).size().unstack(fill_value=0).reindex(
        blocks,fill_value=0).to_numpy()
    np.testing.assert_array_equal(check,base['n'][:,0,-1])
    del old
    print('pre-veto',len(tab),'previous',check.sum(),'spectra',n.sum(),flush=True)
    ref=p.grid.Grid(sources)
    del sources
    return tab,tab.groupby('block').indices,ref


@dataclass
class Detections:
    tree: cKDTree
    z: np.ndarray
    tags: np.ndarray
    clean: np.ndarray
    start: int


def detections(inputs,cat):
    h=inputs[0]
    with e.catalog.table('act') as data,e.catalog.table('xray') as x:
        np.testing.assert_array_equal(data['redshift'].astype(float),cat.z)
        np.testing.assert_allclose(c.points(x['RA_XFIT'],x['DEC_XFIT']),cat.gas,atol=1.e-13)
        clean=data['flags']==0
        np.testing.assert_equal(clean.sum(),8943)
        z=x['BEST_Z'].astype(float)
    for start,xy,redshift,ok in [(0,cat.xy,cat.z,clean),(3,cat.gas,z,np.ones(len(z),bool))]:
        u,v=mt.c.cluster_xy(h,xy)
        tags=np.ones((len(xy),SHIFTS+1),bool)
        for j,dx in enumerate(mt.PIXELS):
            fl=mt.gate.proximity(h,inputs[3],(u+dx,v))
            tags[:,j+1]=fl[:,:2].any(axis=1)
        yield Detections(cKDTree(xy),redshift,tags,ok,start)


def labels(tab,det):
    """Broad radial catalog contrast by field, tag mask and aperture scale."""
    points=cKDTree(c.points(tab.ra.values,tab.dec.values))
    radius=np.sqrt(1.2)*al.RADII[-1]/tab.chi.min()
    out=np.zeros((len(tab),len(FIELDS),SHIFTS+1,3))
    for source in det:
        pairs=points.sparse_distance_matrix(source.tree,radius,output_type='ndarray')
        i,j=pairs['i'],pairs['j']
        same=abs(tab.z.values[i]-source.z[j])<.03*(1.+tab.z.values[i])
        cuts=[same,same&source.clean[j],~same] if source.start==0 else [same,~same]
        a2=p.r.b.INNER*tab.chi.values[i]**2
        r2=(pairs['v']*tab.chi.values[i])**2
        for k,r in enumerate(al.RADII):
            idx=np.searchsorted(al.BINS,(r2-a2)/(r*r-a2),side='right')-1
            valid=(idx>=0)&(idx<4)  # final band has zero coefficient in the broad contrast
            for m,keep in enumerate(cuts):
                use=valid&keep
                band=idx[use]
                weight=e.H[band]*np.where(band==1,.5,1.)
                np.add.at(out[:,source.start+m,:,k],i[use],source.tags[j[use]]*weight[:,None])
    return out


def direct(row,det):
    """All detection positions with angular separations via Z28's independent formula."""
    out=np.zeros((len(FIELDS),SHIFTS+1,3))
    a=row.rename(columns={'q':'weight'})
    for source in det:
        for j,keep in enumerate(source.tags.T):
            def value(use):
                if not use.any():
                    return np.zeros((2,3))
                bands=p.r.direct(a,source.tree.data[use],source.z[use])
                return np.einsum('kbf,b->fk',bands,e.H)
            matched,other=value(keep)
            if source.start==0:
                out[:3,j]=[matched,value(keep&source.clean)[0],other]
            else:
                out[3:,j]=[matched,other]
    return out
