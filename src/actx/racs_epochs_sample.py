"""Z85. Two-epoch radio selection and paired ACT outcomes."""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from . import racs_epochs_data as a,radio_spectral_sites as h

b=a.b
s,q=h.s,h.q
GRID=h.a.GRID
EDGES={'main':np.array([40.,55.,80.,120.,180.,300.]),
       'faint':np.array([20.,25.,30.,35.,40.])}
CASES=['main','peak','raw','local25','local80','first','second','small','broad','narrow','far',
       'tight','loose','resolved','shape','clean','bright','mid','noise','compact','raw_center',
       'required','match20','match60','short','four','unclipped','dec','trend','coord2']


@dataclass
class Sample:
    index: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    delta: np.ndarray
    y: np.ndarray
    x: np.ndarray
    cell: np.ndarray
    names: list


def locations(ra,dec,tab):
    """Angular distances in arcsec for translated, unshifted and required S centers."""
    r=h.query(tab,ra,dec,.5,False)
    return {'distance':r['distance'],'native':h.query(tab,ra,dec,0.,False)['distance'],
       'required':h.query(tab,ra,dec,.5,True)['distance']}


def scene(v,z):
    i=z['index']
    ra,dec=a.positions(v,i)
    tab=h.centers()['S']
    w=locations(ra,dec,tab)
    w['flags']=z['flags']
    x,y=a.positions(dict(ra=v['p_ra'],dec=v['p_dec']),i)
    w['coord2']=h.query(tab,x,y,.5,False)['distance']
    ok=w['flags']&2>0
    if np.any((w['distance']<=60.)&ok&(w['flags']&4>0)):
        raise ArithmeticError('nearby translated center without rejection')
    j=np.full(len(v['id']),-1)
    j[i]=np.arange(len(i))
    w['idx']=j
    return w


def labels(w,j,case):
    pos=np.r_[0,1:5] if case=='short' else np.r_[0,5:9]
    z=w['flags'][j][:,pos]
    ok=z&2>0
    support=ok[:,0]&(ok[:,1:].sum(axis=1)>=(4 if case=='four' else 2))
    count=np.maximum(ok[:,1:].sum(axis=1),1)
    k={'raw_center':'native','required':'required','coord2':'coord2'}.get(case,'distance')
    radius={'match20':20.,'match60':60.}.get(case,40.)
    result={}
    for name,values in [('site',w[k][j][:,pos]<=radius),('reject',z&4==0),
                        ('inpaint',z&32==0),('wide',z&8==0)]:
        on=values[:,0].astype(float)
        off=(values[:,1:]&ok[:,1:]).sum(axis=1)/count
        result.update({name:on-off,name+'_on':on,name+'_off':off})
    result['remaining']=result['reject']-result['site']
    return support,result


def cells(ra,dec,flux,band,case):
    k=EDGES[band]
    y=np.searchsorted(k,flux,side='right')-1
    if np.any((y<0)|(y>=len(k)-1)):
        raise ValueError('brightness bin')
    n=2.5 if case=='dec' else 5.
    return s.region(ra)*1000+np.floor((dec+55.)/n).astype(int)*10+y


def mask_area(v,area):
    return v['dec']< -40. if area=='south' else v['dec']>=-40.


def build(v,w,cal,group,area,band='main',case='main',records=None):
    i,c,n,r=cal
    j=w['idx'][i]
    if np.any(j<0) or case not in CASES or area not in b.AREAS:
        raise ValueError('position or case')
    good,y=labels(w,j,case)
    flux=v['avg'][i]
    edges=EDGES[band]
    ok=mask_area(v,area)[i]&(flux>=edges[0])&(flux<edges[-1])
    if records is not None:
        rec=dict(area=area,code=group,band=band,before=ok.sum())
    ok&=np.isfinite(c[:,0])
    if records is not None:
        rec.update(local=ok.sum(),footprint=(ok&(w['flags'][j,0]&2>0)).sum())
    ok&=good
    if case in ['mid','bright']:
        ok&=(flux>=80.) if case=='bright' else (flux<80.)
    if case=='clean':
        ok&=(v['flux'][i]>=25.)&(v['p_flux'][i]>=25.)
    if case=='noise':
        ok&=(v['p_noise'][i]<.4)&(v['noise'][i]<.5)
    if case=='compact':
        ok&=(v['wide'][i]<1.07)&(v['p_wide'][i]<1.10)
    if records is not None:
        sub=flux[ok]
        rec.update(n=ok.sum(),median=np.median(sub),fields=len(np.unique(v['p_field'][i[ok]])),
           calibration=np.median(c[ok,0]),radius=np.median(r[ok]),radius90=np.quantile(r[ok],.9),
           n_neighbors=np.median(n[ok]),center=y['site_on'][ok].sum(),
           expected=y['site_off'][ok].sum(),rejected=y['reject_on'][ok].sum())
        records.append(rec)
    names=list(y)
    z=i[ok]
    ra=v['ra'][z]
    dec=v['dec'][z]
    delta=v['lr'][z]-c[ok,0]
    if case=='peak':
        delta=v['pk'][z]-c[ok,1]
    if case=='raw':
        delta=v['lr'][z]
    u=delta if case=='unclipped' else np.clip(delta,-b.CAP,b.CAP)
    ff={'first':v['flux'],'second':v['p_flux']}.get(case,v['avg'])[z]
    g=np.log(ff/80.)
    x=[abs(u)/.1,u/.1,g,g*g]
    if case=='shape':
        x.extend([v[k][z] for k in ['wide','p_wide','sep','noise','p_noise','p_radius']])
    if case=='trend':
        x.extend([dec,(ra%18.)/18.])
    return Sample(z,ra,dec,delta,np.column_stack(list(y.values()))[ok],np.column_stack(x),
           cells(ra,dec,flux[ok],band,case),names)


def calibration(v,group):
    @lru_cache(maxsize=None)
    def select(key):
        return b.calibrated(v,group,key)
    def resolve(case):
        choices=['local25','local80','small','broad','tight','loose','narrow','far','resolved']
        return select(case if case in choices else 'main')
    return resolve
