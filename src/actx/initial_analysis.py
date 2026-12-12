"""S5. Locate a change in the mean of a radius mark across the initial stellar aperture."""
import numpy as np
import pandas as pd
from .initial_pairs import E,inputs
from .pivotal import masks,weights,intercepts
from .pivotal_analysis import OUT,holm
from .edge_inference import ratio_info,evaluation
from .exclusion import arcmin_mpc

POWERS={'preprint_1_3':1./3.,'published_2_3':2./3.}
KEYS=['primary','separated']


def radius(a,exponent):
    return E(a.z.values)**(-exponent)


def selection(a,key):
    if key in ['primary','negative','all']:
        return np.ones(len(a),bool)
    return np.isfinite(a.ref.values)


def count(p,r,use,scheme='data',h=.1,**kw):
    assert r.max()*(1.+h)<=p['hi'] and r.min()*(1.-h)>=p['lo']
    w=weights(p,scheme)
    take=use&(w!=0.)
    j=p['i'][take]
    return intercepts(p['n'],j,p['r'][take]/r[j],w[take],h=h,**kw)


def test(a,k,q,y=None,**kw):
    if y is None:
        y=a.S.values
    v=ratio_info(a,y,q,k,**kw)
    e=evaluation(v)
    e['den_t']=e['denominator']/e['den_se']
    e['inside_mean']=e['mark_in']/e['inside']
    e['outside_mean']=e['mark_out']/e['outside']
    return {key:e[key] for key in ['n','blocks','inside','outside','denominator','den_se','den_t','average',
                    'inside_mean','outside_mean','centered','se','t','p','max_var','effective']}


def primary(a,p,b):
    trials=[]
    paired=[]
    for key in KEYS:
        k=selection(a,key)
        q=[]
        for name,g in POWERS.items():
            u=count(p,radius(a,g),b[key])
            e=test(a,k,u)
            trials.append(dict(window=key,rule=name,**e))
            q.append(u)
        paired.append(dict(window=key,rule='preprint-published',**test(a,k,q[0]-q[1])))
    df=pd.DataFrame(trials)
    df['holm_4']=holm(df.p)
    df['positive']=(df.t>0.)&(df.holm_4<.05)
    print(df.round(7).to_string(index=False),flush=True)
    print(pd.DataFrame(paired)[['window','centered','se','t','p']].round(6),flush=True)
    df.to_csv(OUT/'initial_primary.csv',index=False,float_format='%.12g')
    pd.DataFrame(paired).drop(columns=['inside_mean','outside_mean']).to_csv(
        OUT/'initial_paired.csv',index=False,float_format='%.12g')


def checks(a,p,b):
    rows=[]
    angle=a.r500.values*arcmin_mpc(a.z.values)
    z=a.z.values
    groups=[np.floor(z*20.+1.e-10),a.source,a.spec]
    r=a.logR-a.groupby(groups).logR.transform('mean')
    s=a.S-a.groupby(groups).S.transform('mean')
    for name,g in POWERS.items():
        rad=radius(a,g)
        print(name,rad.min(),rad.max(),flush=True)
        for key in ['primary','separated','remote','negative','tight','precise']:
            k=selection(a,key)
            u=count(p,rad,b[key])
            def report(label,y=u,mask=None,mark=None,**kw):
                keep=k if mask is None else k&np.asarray(mask)
                e=test(a,keep,y,mark,**kw)
                rows.append(dict(window=key,rule=name,variant=label,**e))
            report('main')
            for mark in ['logR','logM','logN','richness','bcg','z','source','guard8']:
                report(mark,mark=a[mark].values)
            report('logR_strata',mark=r.values)
            report('S_strata',mark=s.values)
            report('random',count(p,rad,b[key],'random'))
            if key not in KEYS:
                continue
            for tag,mask in [('low_mass',a.mass<1.),('high_mass',a.mass>=1.),('N10',a.Ngal>=10),
                             ('below_N10',a.Ngal<10),('spec',a.spec==1),('photo',a.spec==0),
                             ('exact',a.match),('i',a.source==1),('no_i',a.source==2),
                             ('low_z',z<=.7),('high_z',z>.7),('north',a.dec>=20.),('south',a.dec<20.),
                             ('small',angle<1.15),('large',angle>=1.15),
                             ('strict',(a.guard8>=.8)&(a.guard30>=.85)),
                             ('S1',a.selected),('internal',a.r500<.8*rad)]:
                report(tag,mask=mask)
            report('wide_grid',width=12.)
            report('shift',offset=3.)
            for scheme in ['deep','net','raw','no_imaging']:
                report(scheme,count(p,rad,b[key],scheme))
            for h in [.025,.05,.075,.15,.20]:
                report(f'h{h:.3f}',count(p,rad,b[key],h=h))
            report('donut',count(p,rad,b[key],donut=.005))
            report('quadratic',count(p,rad,b[key],order=2))
    pd.DataFrame(rows).to_csv(OUT/'initial_checks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    a,p=inputs(.50,1.20)
    b=masks(a,p)
    primary(a,p,b)
    checks(a,p,b)
