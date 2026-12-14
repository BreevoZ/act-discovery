"""Z87. Joint RACS, earlier radio and microwave labels with fixed sky supports."""
import numpy as np
import pandas as pd
from . import racs_spt_sample as u,racs_transfer_data as tr
from .compact import write_csv

b,s,d=u.b,u.s,tr.d
NORTH=np.log(1400./887.5)
LEGACY=np.log(1400./843.)
TARGETS=['south','north','both','spt']


def write(key,rows):
    write_csv(u.o.ROOT/'results'/('racs_increment_'+key+'.csv'),pd.DataFrame(rows))


def radio(v,r):
    i=r.index
    obs=dict(index=i,ref=v['index'][i],r1=v['id'][i],r2=v['p_id'][i],code=r.code,
           F=r.flux,D=r.delta)
    for col in ['ra','dec','lat','flux','p_flux','wide','p_wide','noise','p_noise',
                'sep','radius','p_radius','p_beam1','p_beam2','lr','p_random','p_sigma',
                'tile','p_field','near','p_near']:
        obs[col]=v[col][i]
    tab=pd.DataFrame(obs)
    if not all(tab[k].is_unique for k in ['index','ref','r1','r2']):
        raise ValueError('duplicate radio identity')
    np.testing.assert_array_equal(tab.ra,r.ra[:,0])
    np.testing.assert_allclose(tab.F,np.sqrt(tab.flux*tab.p_flux))
    return tab


def alignment(tab,pairs):
    x=np.concatenate([v['index'] for v in pairs])
    idx=np.argsort(x)
    if len(np.unique(x))!=len(x):
        raise ValueError('ambiguous low1 identity')
    j=idx[np.searchsorted(x[idx],tab.ref.values)]
    def col(k):
        return np.concatenate([v[k] for v in pairs])[j]
    for name,key in [('ref','index'),('r1','ref_id'),('ra','ra'),('dec','dec'),
                     ('flux','flux'),('near','near')]:
        np.testing.assert_array_equal(tab[name].values,col(key))
    old={k:col('p_'+k) for k in ['flux','compact','near','error','ra','dec']}
    old.update({k:col(k) for k in ['row','back','sep']})
    if len(np.unique(old['row'][old['back']]))!=old['back'].sum():
        raise ValueError('older identity reuse')
    return old


def eligible(old,radius=10.):
    return (old['back']&(old['sep']<=radius)&(old['near']>90.)&
              np.isfinite(old['flux'])&(old['flux']>0.))


def earlier(tab):
    w=tab.copy()
    for short,tag,extra,ok in [('s','sumss','S3',w.dec< -30.),('n','nvss','N2',w.dec>=-40.)]:
        old=alignment(w.loc[ok],[d.collect(tag),tr.collect(extra)])
        for k,val in old.items():
            w.loc[ok,short+'_'+k]=val.astype(float)
        for limit in [5,10]:
            w[short+str(limit)]=False
            w.loc[ok,short+str(limit)]=eligible(old,limit)
    w['H']=np.log(w.s_flux.where(w.s10)/w.F)
    w['A']=np.log(w.n_flux.where(w.n10)/w.F)/NORTH
    w['B']=np.log(w.n_flux.where(w.n10)/w.s_flux.where(w.s10))/LEGACY
    good=w.n10&w.s10
    np.testing.assert_allclose(w.B[good]*LEGACY,w.A[good]*NORTH-w.H[good],atol=2.e-12)
    return w


def microwave(v,z,r,tab,with_spt=True):
    w=s.scene(v,z)
    j=w['idx'][r.index]
    if np.any(j<0):
        raise ValueError('outside support')
    ok,y=s.labels(w,j,'main')
    tab['act']=ok
    tab['site']=y['site_on']
    tab['off']=y['site_off']
    tab['reject']=y['reject_on']
    if with_spt:
        lat=u.o.SkyCoord(r.ra,r.dec,unit='deg').galactic.b.deg
        dist=u.distances(u.cat.read(),r)
        mask,pos,good=u.support(r,lat,'main','main')
        other,j2,g2=u.support(r,lat,'faint','main')
        np.testing.assert_array_equal(pos,j2)
        np.testing.assert_array_equal(good,g2)
        raw=u.labels(dist,pos,good)
        tab['spt']=mask|other
        tab['sync']=raw['sync_on']
        tab['sync_off']=raw['sync_off']
    return tab


def collect(with_spt=True):
    v,z=u.a.collect()
    r=u.radio(v)
    tab=earlier(radio(v,r))
    return microwave(v,z,r,tab,with_spt)


def select(w,key,radius=10):
    if key not in TARGETS or radius not in [5,10]:
        raise ValueError('support')
    sky={'south':w.dec< -40.,'north':w.dec>=-40.,
         'both':(w.dec>=-40.)&(w.dec< -30.),'spt':w.dec< -40.}[key].values
    is_spt=key=='spt'
    sky=sky&w['spt' if is_spt else 'act'].values
    rows=w[sky].copy()
    rows['y']=rows['sync' if is_spt else 'site']
    rows['offset']=rows['sync_off' if is_spt else 'off']
    rows['found']=True
    for tag in tags(key):
        rows['found']&=rows[tag+str(radius)]
    return rows


def tags(key):
    return dict(south='s',north='n',both='sn',spt='s')[key]


def selection(rows,key,out):
    for band,m in [('all',rows.F>0.),('bright',rows.F>=40.),('faint',rows.F<40.)]:
        for found in [True,False]:
            w=rows[m&(rows.found==found)]
            info=dict(target=key,band=band,matched=int(found),total=m.sum(),n=len(w),
                     events=w.y.sum(),expected=w.offset.sum(),rate=w.y.mean(),
                     flux=w.F.median(),tail=(abs(w.D)>=.2).sum())
            if len(w) and found:
                for name in ['H','A','B']:
                    if w[name].notna().all():
                        x=w[name]
                        info.update({name+pos:z for pos,z in zip(['10','50','90'],
                                 np.quantile(x,[.1,.5,.9]),strict=True)})
            out.append(info)


def shape(w):
    f=np.log(w.F.values/80.)
    u=(w.dec.values+40.)/10.
    x={'constant':np.ones(len(f)),'f':f,'f2':f*f,'dec':u,'dec2':u*u,'M':w.code.values}
    for pre in ['','p_']:
        r=np.clip((w[pre+'wide'].values-1.)/.06,-3.,3.)
        x.update({pre+'size':r,pre+'size2':r*r,
             pre+'rms':np.clip((w[pre+'noise'].values-.3)/.15,-3.,3.),
             pre+'radius':np.clip(w[pre+'radius'].values/2.,0.,4.)})
    x.update(sep=w.sep.values/2.,major=(w.p_beam1.values-15.)/5.,minor=(w.p_beam2.values-12.)/5.)
    return x


def older(x,w,key):
    f=x['f']
    for tag in tags(key):
        x[tag+'_sep']=w[tag+'_sep'].values/4.
        x[tag+'_point']=w[tag+'_compact'].values
    # The both-survey model includes the older-only spectral slope as well.
    for name in dict(north='A',south='H',spt='H',both='AHB')[key]:
        if name=='H':
            a=np.clip(w.H.values/.20,-3.,3.)
            hinge=abs(a)
        else:
            a=np.clip(w[name].values,-1.8,.9)+.7
            hinge=np.maximum(a-.2,0.)
        x.update({name:a,name+'2':a*a,name+'_hinge':hinge,
                  name+'_f':f*a,name+'_fhinge':f*hinge})
    return x


def design(w,key,case='main'):
    x=older(shape(w),w,key)
    d=w.lr if case=='raw' else w.D
    value=np.clip(d.values,-b.CAP,b.CAP)/.1
    if case=='quadratic':
        x['square']=value**2
    x.update(signed=value,magnitude=abs(value))
    a=np.column_stack(list(x.values())).astype(float)
    if not np.isfinite(a).all():
        raise ValueError('incomplete feature')
    return a,list(x)
