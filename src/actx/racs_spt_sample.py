"""Z86. Does later ASKAP disagreement mark SPT-SZ millimeter sources?"""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import racs_epochs as m,spt_inputs as cat
from .compact import write_csv

s,a,b=m.s,m.a,m.b
q,o=s.q,b.o


@dataclass
class Radio:
    index: np.ndarray
    code: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    flux: np.ndarray
    delta: np.ndarray
    x: np.ndarray


def write(k,w):
    write_csv(o.ROOT/'results'/('racs_spt_'+k+'.csv'),pd.DataFrame(w))


def window(ra,dec,case='main'):
    l,h,j={'inner':(310.,95.,-42.),'wide':(300.,105.,-40.)}.get(case,(305.,100.,-41.))
    return ((ra>=l)|(ra<h))&(dec>=-55.)&(dec<j)


def radio(v):
    """Use the two radio files only. No ACT region or outcomes in the selection."""
    ids=[]
    parts=[]
    codes=[]
    for j,group in enumerate(b.GROUPS):
        i,c,n,w=b.calibrated(v,group)
        keep=(v['avg'][i]>=20.)&(v['avg'][i]<300.)&np.isfinite(c[:,0])
        ids.append(i[keep])
        codes.append(np.full(keep.sum(),j))
        parts.append(v['lr'][i[keep]]-c[keep,0])
    i=np.concatenate(ids)
    delta=np.concatenate(parts)
    if not np.isfinite(delta).all() or len(np.unique(i))!=len(i):
        raise ValueError('radio identity')
    ra,dec=a.positions(v,i)
    flux=v['avg'][i]
    u=np.clip(delta,-b.CAP,b.CAP)/.10
    f=np.log(flux/80.)
    return Radio(i,np.concatenate(codes),ra,dec,flux,delta,np.c_[abs(u),u,f,f*f])


def catalog(z):
    return dict(sync=z.sync,all=np.ones(len(z),bool),dust=~z.sync,
           numeric=z.pdust<.5,pure=z.pdust<.1,high=z.sync&(z.maximum>=6.),
           clean=z.sync&~z.extended,band95=z.snr_95_ghz>=4.5,band150=z.snr_150_ghz>=4.5,
           band220=z.snr_220_ghz>=4.5,mismatch=z.sync&(z.pdust>=.5))


def distances(z,r):
    xyz=o.rb.xyz(r.ra.ravel(),r.dec.ravel())
    results={}
    for k,sel in catalog(z).items():
        tab=z[sel]
        tree=cKDTree(o.rb.xyz(tab.ra.values,tab.dec.values))
        chord,loc=tree.query(xyz,workers=3)
        obj=tab.index.values[loc]
        angle=b.d.arcsec(chord)
        ll=tab.ra.values[loc]
        dd=tab.dec.values[loc]
        diff=abs(o.geo.vector(r.ra.ravel(),r.dec.ravel(),ll,dd))*60.
        np.testing.assert_allclose(diff,angle,atol=1.e-7,rtol=0.)
        results[k]=angle.reshape(r.ra.shape)
        if k=='sync':
            results['row']=obj.reshape(r.ra.shape)
            # Validate nearest identity across the entire source catalog at difficult separations.
            coord=o.SkyCoord(tab.ra.values,tab.dec.values,unit='deg')
            tests=np.unique(np.r_[np.argsort(abs(angle-40.))[:22],np.argsort(angle)[:8],
                                np.linspace(0,len(loc)-1,24,dtype=int)])
            errs=[]
            for i in tests:
                sep=coord.separation(o.SkyCoord(r.ra.ravel()[i],r.dec.ravel()[i],unit='deg')).arcsec
                if np.argmin(sep)!=loc[i]:
                    raise ArithmeticError('SPT row')
                errs.append(abs(sep.min()-angle[i]))
            if max(errs)>1.e-7:
                raise ArithmeticError('SPT separation')
            results['audit']=(len(tests),max(errs))
    return results


def average(y,ok):
    n=ok[:,1:].sum(axis=1)
    center=y[:,0].astype(float)
    off=(y[:,1:]&ok[:,1:]).sum(axis=1)/np.maximum(n,1.)
    return center,off,center-off


def support(r,lat,band,case):
    edges=s.EDGES[band]
    good=window(r.ra,r.dec,case)&(abs(lat)>20.)
    pos=np.r_[0,1:5] if case=='short' else np.r_[0,5:9]
    ok=good[:,pos]
    mask=(r.flux>=edges[0])&(r.flux<edges[-1])&ok[:,0]&(ok[:,1:].sum(axis=1)>=(4 if case=='four' else 2))
    if case in b.GROUPS:
        mask&=r.code==b.GROUPS.index(case)
    return mask,pos,ok


def labels(dist,pos,ok):
    results={}
    for key,angle in dist.items():
        if key in ['audit','row']:
            continue
        for radius in ([20.,40.,60.,90.] if key=='sync' else [40.]):
            u=angle[:,pos]<=radius
            k=key if radius==40. else key+str(int(radius))
            on,off,gap=average(u,ok)
            results[k]=gap
            results[k+'_on']=on
            results[k+'_off']=off
    return results


def predictors(v,r,band,mask,case='main'):
    i=r.index[mask]
    cell=s.cells(r.ra[mask,0],r.dec[mask,0],r.flux[mask],band,'main')*2+r.code[mask]
    x=r.x[mask]
    if case=='shape':
        x=np.column_stack([x,*[v[k][i] for k in ['wide','p_wide','sep','noise','p_noise','p_radius']]])
    return x,cell
