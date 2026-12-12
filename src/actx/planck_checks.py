"""X3. Redshift, population, mask and foreground splits. Rebuild pair supports under each cut."""
from time import monotonic
from dataclasses import dataclass
import numpy as np
import pandas as pd
from .planck_window import maps,grid,COHORTS,ORDERS,OUT,load
from .planck_power import filtered
from .planck_analysis import fields,designs
from .planck_response import Effect,combine
from .lensing import loc
from .matched_maps import load as act
from .matched_rank import Contrast
from .balance import build

WINDOWS={k:grid()[k] for k in ['long','330','400','480']}
JOINT=['MV','baseline','curl','diff_f150_f090','cibdeproj']
CTRL=['TT_long','PP_long','MV_mf','MV_sub','MV_add','MV_low','MV_middle','MV_below100',
      'logM','bcg','Ngal','z','logR','zmag','w1mag','fraction60','latitude']


@dataclass
class Joined:
    q: pd.DataFrame
    v: pd.DataFrame
    masks: dict


def joins(a,g,key,area,alms):
    sel=(a.cohort==key)&a[area]
    q=a[sel].reset_index(drop=True)
    joint=area=='joint'
    v=fields(q,g[sel].reset_index(drop=True),joint)
    wh=loc(q.ra.values,q.dec.values)
    ell,alm=alms
    cols=JOINT if joint else JOINT[:1]
    masks={}
    names=list(CTRL)
    for k,t in WINDOWS.items():
        y=filtered(ell,alm[:len(cols)],t,wh)
        for j,p in enumerate(cols):
            label=p+'_'+k
            if label in v:
                np.testing.assert_allclose(y[:,j],v[label].values,atol=1.e-9)
            v[label]=y[:,j]
            names.append(label)
        if k=='400':
            np.testing.assert_allclose(v.MV_400,v.MV_to400,atol=1.e-9)
        if joint:
            for var in ['baseline','cibdeproj']:
                test='gap_'+k if var=='baseline' else 'clean_gap_'+k
                v[test]=v['MV_'+k]-v[var+'_'+k]
                names.append(test)
    if joint:
        u,h=act(key,keys=['cibdeproj'])
        ix=pd.Index(u.id).get_indexer(q.id.values)
        assert ix.min()>=0
        masks['source17']=(u.inpaint&u.sources).values[ix]
        masks['act60']=h['mask_60'][ix]>.99
        masks['double60']=masks['act60']&q.inside60.values
        masks['clean']=h['cibdeproj_mask'][ix]>.99
        masks['strict']=masks['clean']&masks['double60']&masks['source17']
        np.testing.assert_allclose(v.cibdeproj_long[masks['clean']],h['cibdeproj_long_beam'][ix][masks['clean']],atol=1.e-9)
        np.testing.assert_allclose(v.baseline_long,v.baseline_long_beam,atol=1.e-9)
        np.testing.assert_allclose(v.curl_long,v.curl_long_beam,atol=1.e-9)
        np.testing.assert_allclose(v.diff_f150_f090_long,v.diff_f150_f090_long_beam,atol=1.e-9)
        names+=['cib4_core','y4_core','tsznull_core','gap_TT','gap_PP']
    else:
        for b in [3,5,10,20]:
            masks['guard'+str(b)]=(q.guard>b).values
        masks['guard5_interior']=(q.guard>5.).values&q.inside60.values
        masks['north20']=(q.dec>20.).values
        masks['south20']=(q.dec<=20.).values
    return Joined(q,v[names],masks)


def cuts(w):
    q=w.q
    mid={'main':.9,'early_photo':.55,'early_spec':.55,'late_photo':1.225}[q.cohort.iloc[0]]
    return dict(all=np.ones(len(q),bool),inside15=q.inside15,inside30=q.inside30,inside60=q.inside60,
        edge60=~q.inside60,latitude30=q.latitude.abs()>30,latitude50=q.latitude.abs()>50,
        lat_low=q.latitude.abs()<=50,gal_north=q.latitude>=0,gal_south=q.latitude<0,
        south=q.dec<=-10,north=q.dec> -10,source1=q.source==1,source2=q.source==2,
        z_low=q.z<=mid,z_high=q.z>mid,m_low=q.mass<.7,m_high=q.mass>=.7,n_low=q.Ngal<=7,
        n_high=q.Ngal>=8,**w.masks)


def fit(q,v,area,key,cut):
    orders=ORDERS if key=='main' else ['M']
    if cut=='all':
        orders=orders+['M_pooled']
    for name,d in designs(q,orders):
        yield name,d
    if key=='main' and cut=='all':
        yield 'M_small',Contrast(q,key='logM',width=3.)
        yield 'M_large',Contrast(q,key='logM',width=12.)
        yield 'M_shift',Contrast(q,key='logM',offset=3.,shift=.01)
        yield 'M_at_B_fine',build(q,'logM',style='fine')
        yield 'B_at_M_fine',build(q,'bcg',style='fine')


def flatten(e,y,info):
    n=len(e.b)
    var=(e.z*e.z).sum(axis=0)*n/(n-1.)
    se=np.sqrt(var)
    use=np.flatnonzero(se>1.e-12)
    return [dict(**info,blocks=n,field=y[i],value=e.m[i],se=se[i],t=e.m[i]/se[i]) for i in use]


def pool(stash,out):
    tab=pd.read_csv(OUT/'pr4_gaussian_se.csv').query(
        'noise=="isotropic" & field=="MV" & ordering=="M"').set_index(['sample','band'])
    combos=[]
    for (cut,name),data in stash.items():
        if len(data)!=len(COHORTS):
            continue
        for t in WINDOWS:
            cols=[p+'_'+t for p in JOINT+['gap','clean_gap']]
            labels=[c for c in cols if all(c in d[0] for d in data.values())]
            w=[1./tab.loc[(key,t),'model_se']**2 for key in data]
            m=[]
            for names,e in data.values():
                j=[names.index(h) for h in labels]
                m.append(Effect(e.m[j],e.z[:,j],e.b))
            u=combine(m,w)
            info=dict(sample='pooled',area='joint',cut=cut,ordering=name,n=np.nan,support=np.nan,pairs=np.nan)
            combos.extend(flatten(u,labels,info))
    out.extend(combos)


def run():
    start=monotonic()
    a,g=load()
    alms=maps(which=JOINT)
    stash={}
    rows=[]
    for key,area in [('main','distant')]+[(key,'joint') for key in COHORTS]:
        w=joins(a,g,key,area,alms)
        for cut,k in cuts(w).items():
            q=w.q[k].reset_index(drop=True)
            if len(q)<1500:
                print('little support',area,key,cut,len(q),flush=True)
                continue
            v=w.v[k].reset_index(drop=True)
            if cut not in ('clean','strict'):
                v=v[[p for p in v if not p.startswith(('cibdeproj_','clean_gap_'))]]
            for name,d in fit(q,v,area,key,cut):
                h=d.evaluate(v)
                e=Effect(h.mean,h.scores,h.block)
                if area=='joint' and name in ('M','M_pooled'):
                    stash.setdefault((cut,name),{})[key]=(h.names,e)
                info=dict(sample=key,area=area,cut=cut,ordering=name,n=len(q),
                          support=d.meta.get('supported',d.meta.get('support')),pairs=d.meta['pairs'])
                rows.extend(flatten(e,h.names,info))
                del h,d
        print(key,area,len(rows),round(monotonic()-start,1),flush=True)
    pool(stash,rows)
    df=pd.DataFrame(rows)
    print(df.query('sample=="pooled" & field=="gap_330"')[['cut','ordering','value','se','t']].round(6).to_string(index=False))
    print(df.query('area=="distant" & field=="MV_long" & ordering=="M_at_B"')[['cut','support','value','se','t']].round(6).to_string(index=False))
    df.to_csv(OUT/'pr4_checks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
