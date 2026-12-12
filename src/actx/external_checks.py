"""Testing changes in ACT marks, footprint, population, scale and angular response."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .external_maps import inputs
from .external_stats import Experiment,terms,attenuate,learn,test_sample,OUT
from .external_analysis import spectroscopic
from .edge_analysis import fields
from .response_analysis import signed
from .robustness import xyz
from .cap_mask import good_caps


def margin(train,a):
    t=cKDTree(xyz(train.ra.values,train.dec.values))
    d=t.query(xyz(a.ra.values,a.dec.values),workers=4)[0]
    return 2*np.degrees(np.arcsin(.5*d))


def options(a,train):
    dist=margin(train,a)
    ex=a.external.values
    yield 'base',ex,{}
    for name,s in [('i',a.source==1),('no_i',a.source==2),('low_z',a.z<=.9),('high_z',a.z>.9),
                   ('a70',a.ratio<=.70),('N10',a.Ngal>=10),('M70',a.mass>=.7),
                   ('above_equator',a.dec>=0.),('below_equator',a.dec<0.),
                   ('W1bright',a.w1mag<18.),('W1faint',a.w1mag>=18.),
                   ('margin1',dist>1.),('margin3',dist>3.),('margin6',dist>6.)]:
        yield name,ex&np.asarray(s),{}
    for key,kwargs in [('width3',dict(width=3.)),('width12',dict(width=12.)),('shift',dict(offset=3.)),
                       ('fine_z',dict(bins=20)),('local2',dict(local=2)),('local6',dict(local=6))]:
        yield key,ex,kwargs


def skies(g):
    for key in ['cib4','y4','cib','cib2','y','tsznull']:
        v=g[key]
        for tag,y in [('core',v[:,0]-v[:,2]),('mid',v[:,1]-v[:,2]),('broad',v[:,2]),('outer',v[:,8])]:
            yield 'y',key+'_'+tag,(y,np.ones(len(y),bool))
    for key in ['baseline_wide','baseline_small','baseline_low','baseline_long',
                'polonly_main','tonly_main','curl_main','diff_f150_f090_main','cibdeproj_main']:
        yield 'k',key,(g[key],g[key.rsplit('_',1)[0]+'_mask']>.99)


def screens(a,g):
    ex=a.external.values
    assert a['mask'].all()
    for label,s in [('source17',a.sources&a.inpaint),('common',g['baseline_mask']>.99),
                    ('strict_k',g['mask_60']>.99),('below30',a.dec<-30.)]:
        yield label,ex&np.asarray(s)
    for r in [1.,3.,8.]:
        k=ex.copy()
        for key in ['sources','inpaint']:
            k&=good_caps(key,a.ra.values,a.dec.values,r)
        yield 'source'+str(int(r)),k
    yield 'all_a',~a.shared.values
    yield 'shared',a.shared.values&~a.train.values&(a.ratio.values<=.8)


def row(a,field,label,coef,y,k,**kw):
    if np.sum(k)<500:
        return []
    t=test_sample(a,y,k,**kw)
    if t.G<10:
        return []
    info=dict(field=field,variant=label,n=t.N,blocks=t.G,strata=len(t.strata))
    r=terms(t,coef,False)
    if field in ['x','q']:
        v=attenuate(t,coef,1. if field=='x' else -1.,independent=False)
        info['attenuation_p']=v['p']
    print(field,label,t.N,round(r[0]['value'],6),round(r[0]['se'],6),flush=True)
    return [{**info,**{k:z[k] for k in ['model','sd','value','se','p','effective',
             'slope','M_value','M_se','N_value','N_se','free_value','free_se'] if k in z}} for z in r]


def run(e):
    coef,means,blocks=learn(e)
    a,g=inputs()
    train=e.a[e.keep]
    rows=[]
    sky=fields(g)
    for label,k,kw in options(a,train):
        for m,(y,f) in sky.items():
            rows.extend(row(a,m,label,coef,y,k&f,**kw))
    for label,k in screens(a,g):
        for m,(y,f) in sky.items():
            rows.extend(row(a,m,label,coef,y,k&f))
    for m,label,(y,f) in skies(g):
        rows.extend(row(a,m,label,coef,y,a.external.values&f))
    d,h=spectroscopic(e,blocks)
    for label,k,kw in options(d,train):
        for j,m in enumerate(['x','q']):
            rows.extend(row(d,m,label,coef,h[:,j],k,**kw))
    for name,s in [('spec',d.spec==1),('photo',d.spec==0),('low_mass',d.mass<1.),
                   ('tight',(d.guard8>=.8)&(d.guard30>=.85)),('match',d.match),
                   ('southern',d.dec<20.),('northern',d.dec>=20.)]:
        for j,m in enumerate(['x','q']):
            rows.extend(row(d,m,name,coef,h[:,j],d.external.values&np.asarray(s)))
    for j,m in enumerate(['x','q']):
        k=d.shared&~d.train&d.eligible
        rows.extend(row(d,m,'shared',coef,h[:,j],k.values))
    for name,kw in [('front',dict(key='front')),('back',dict(key='back')),
                    ('remote',dict(key='remote')),('precise',dict(key='precise')),
                    ('raw',dict(scheme='raw')),('net',dict(scheme='net')),('random',dict(scheme='random')),
                    ('narrow',dict(hx=.10,hq=.05)),('wide',dict(hx=.24,hq=.15))]:
        r=signed(d,e.p,**kw)
        for j,m in enumerate(['x','q']):
            rows.extend(row(d,m,name,coef,r[:,j],d.external.values))
    out=pd.DataFrame(rows)
    out.to_csv(OUT/'external_checks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run(Experiment(store=True))

