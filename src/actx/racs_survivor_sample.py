"""Z92. Conditional microwave map outcomes for paired ASKAP measurements."""
import numpy as np
from . import racs_survivor_data as d,racs_dispersion_sample as cells
from .radio_direct import matched
from .racs_epochs_radio import CAP

b,s,u=d.b,d.s,d.u
MAPS,RADII=d.MAPS,d.RADII
CASES=['main','ref24','clear6','clear10','four','bright','faint','S','M','shape','older',
       'adjusted','no_cluster','isolated','strict','trim','cap','peak','earlier','later','raw',
       'uncapped','field','coarse','fine','compact','required4','both_radius','two_sided']
LIMITS=[0.,.025,.05,.075,.10,.15,.20,.30,np.inf]


def enrich(w):
    v=u.b.matched()
    pk=np.full(len(v['ra']),np.nan)
    for group in u.b.GROUPS:
        i,c,_,_=u.b.calibrated(v,group)
        pk[i]=v['pk'][i]-c[:,1]
    data=b.earlier(w)
    data['pk']=pk[w['index'].values]
    if not np.isfinite(data.pk).all():
        raise ValueError('peak ratio')
    return data


def positions(flags,case):
    r={'clear6':1,'clear10':2}.get(case,0)
    clear=d.d.clear(flags,r)
    sub=clear[:,5:9] if case=='ref24' else clear[:,1:5]
    valid=clear[:,0]&(sub.sum(axis=1)>=(4 if case=='four' else 2))
    if case=='both_radius':
        valid&=clear[:,5:9].sum(axis=1)>=2
    if case=='required4':
        valid&=(flags[:,5:9]&2>0).all(axis=1)
    return valid,sub


def sky(w,key):
    if key not in ['south','north']:
        raise ValueError('region')
    return w.dec.values< -40. if key=='south' else w.dec.values>=-40.


def prior(w,key):
    north=key=='north'
    a=(np.clip(w.A.values,-1.8,.9)+.7 if north else np.clip(w.H.values/.2,-3.,3.))
    h=np.maximum(a-.2,0.) if north else abs(a)
    return np.column_stack([a,a*a,h,w['n_compact' if north else 's_compact'].values])


def design(w,key,case):
    if case not in CASES:
        raise ValueError('case')
    f=w.F.values
    g=np.log((w.flux.values if case=='earlier' else w.p_flux.values if case=='later' else f)/80.)
    r=w.lr.values if case=='raw' else w.pk.values if case=='peak' else w.D.values
    a=(r if case=='uncapped' else np.clip(r,-CAP,CAP))/.1
    x=np.column_stack([abs(a),a,g,g*g])
    if case in ['shape','adjusted']:
        z=np.column_stack([w[k] for k in ['wide','p_wide','sep','noise','p_noise','p_radius']])
        x=np.c_[x,z]
    if case=='adjusted':
        x=np.c_[x,prior(w,key)]
    edges=cells.EDGES
    if case=='fine':
        edges=np.sort(np.r_[edges,np.sqrt(edges[1:]*edges[:-1])])
    c=np.searchsorted(edges,f,side='right')-1
    if np.any((c<0)|(c>=len(edges)-1)):
        raise ValueError('flux cells')
    if case=='field':
        cell=w.p_field.values
    elif case=='coarse':
        cell=np.zeros(len(f),int)
    else:
        cell=s.s.region(w.ra.values)*10+np.floor((w.dec.values+55.)/5.).astype(int)
    cell=(cell*2+w.code.values)*len(edges)+c
    return x,cell


def support(w,z,key,case):
    ok,sub=positions(z['flags'],case)
    ok=ok&sky(w,key)
    if case in ['older','adjusted']:
        ok&=w['s10' if key=='south' else 'n10'].values
    if case in ['S','M']:
        ok&=w.code.values==u.b.GROUPS.index(case)
    if case in ['bright','faint']:
        ok&=(w.F.values>=40.) if case=='bright' else (w.F.values<40.)
    if case in ['no_cluster','strict']:
        ok&=(z['cluster']>10.)&(z['xray']>10.)
    if case in ['isolated','strict']:
        ok&=(w.near.values>180.)&(w.p_near.values>180.)
    if case in ['compact','strict']:
        ok&=(w.wide.values<1.07)&(w.p_wide.values<1.10)
    if case=='two_sided':
        ok&=(w.flux.values>=25.)&(w.p_flux.values>=25.)
    return ok,sub


def prepare(w,z,key,case):
    ok,sub=support(w,z,key,case)
    columns=np.r_[0,5:9] if case=='ref24' else np.r_[0,1:5]
    field=z['field'][ok][:,columns]
    values=matched(field,sub[ok])
    eligible=w[ok].copy()
    if case in ['trim','cap']:
        pair=values[:,2]
        if case=='trim':
            keep=np.ones(len(eligible),bool)
            for k in [0,1]:
                lim=np.quantile(pair[:,k,1],[.005,.995])
                keep&=(pair[:,k,1]>=lim[0])&(pair[:,k,1]<=lim[1])
            eligible=eligible[keep]
            values=values[keep]
        else:
            limit=np.array([5.,30.,5.,5.])[None,:,None]
            # Restrict on and off separately to preserve their paired identity.
            values[:,:2]=np.clip(values[:,:2],-limit,limit)
            values[:,2]=values[:,0]-values[:,1]
    x,cell=design(eligible,key,case)
    return eligible,values,x,cell


def flow(out,w,z,key):
    f=z['flags']
    clear=d.d.clear(f)
    for code in ['all','S','M']:
        base=sky(w,key)
        if code!='all':
            base=base&(w.code.values==u.b.GROUPS.index(code))
        for band in ['full','bright','faint']:
            use=base if band=='full' else base&((w.F.values>=40.) if band=='bright' else (w.F.values<40.))
            a=abs(w.D.values)
            for i,(lo,hi) in enumerate([(0.,np.inf),*zip(LIMITS[:-1],LIMITS[1:],strict=True)]):
                take=use&(a>=lo)&(a<hi)
                if not take.any():
                    continue
                valid=take&clear[:,0]
                rec=dict(area=key,code=code,band=band,bin=i-1,n=take.sum(),
                           median_F=np.median(w.F.values[take]),mean_D=a[take].mean(),
                           S=(take&(f[:,0]&4>0)).sum(),I=(take&(f[:,0]&32>0)).sum(),
                           clear=valid.sum(),fraction=valid.sum()/take.sum())
                for case in ['main','ref24','four','clear6','clear10']:
                    rec[case]=(take&positions(f,case)[0]).sum()
                out.append(rec)
