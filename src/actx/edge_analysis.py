"""S2. Pre-declared ACT mark contrasts and exploratory checks at the WH24 edge."""
import numpy as np
import pandas as pd
from .edge_maps import read
from .edge_inference import ratio_info,evaluation,resample
from .pivotal_pairs import INFO,inputs
from .pivotal_analysis import PATH,OUT,selections,SELECT,holm
from .pivotal import apply,masks


def load():
    a=pd.read_csv(INFO,float_precision='round_trip')
    k,g=read(a)
    with np.load(PATH) as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        q={key:z[key][k] for key in z.files if key!='ids'}
    b=a.iloc[k].reset_index(drop=True)
    assert b.selected.all()
    return b,g,q,k


def fields(g):
    y=g['cib4'][:,0]-g['cib4'][:,2]
    return {'y':(y,np.ones(len(y),bool)),'k':(g['baseline_main'],g['baseline_mask']>.99)}


def primary(a,f,q):
    rows=[]
    for th in SELECT:
        for name,(y,keep) in f.items():
            v=ratio_info(a,y,q['primary'],keep&selections(a,'primary',th))
            rows.append(dict(threshold=th,field=name,**evaluation(v),**resample(v)))
    df=pd.DataFrame(rows)
    df['holm_4']=holm(df.p)
    print(df.T.to_string(),flush=True)
    df.to_csv(OUT/'edge_primary.csv',index=False,float_format='%.12g')


def compute(a,f,q,key='primary',variant='default',mask=None,thresholds=SELECT,**kw):
    out=[]
    for th in thresholds:
        for name,(y,keep) in f.items():
            sel=keep&selections(a,key,th)
            if mask is not None:
                sel&=mask
            if not sel.any():
                out.append(dict(window=key,variant=variant,threshold=th,field=name,n=0,blocks=0))
                continue
            v=ratio_info(a,y,q,sel,**kw)
            out.append(dict(window=key,variant=variant,threshold=th,field=name,**evaluation(v)))
    return out


def check(a,f,g,q,k):
    out=[]
    for key in q:
        out+=compute(a,f,q[key],key=key)
    u=q['primary']
    out+=compute(a,f,u,variant='threshold',thresholds=range(7,21))
    for label,mask in [('common',g['baseline_mask']>.99),('strict',g['mask_60']>.99),
                       ('source',g['sources']&g['inpaint']),('high_z',a.z>.70),
                       ('low_z',a.z<=.70),('spec',a.spec==1),('photo',a.spec==0),
                       ('matched',a.match),('north',a.dec>=20.),('south',a.dec<20.),
                       ('above_equator',a.dec>=0.),('below_equator',a.dec<0.),
                       ('i',a.source==1),('no_i',a.source==2),('low_mass',a.mass<1.),
                       ('high_mass',a.mass>=1.),('radius',a.ratio<=.70),
                       ('coverage',(a.guard8>=.8)&(a.guard30>=.85))]:
        out+=compute(a,f,u,variant=label,mask=np.asarray(mask))
    out+=compute(a,f,u,variant='shift',offset=3.)
    out+=compute(a,f,u,variant='wide',width=12.)
    b,p=inputs()
    np.testing.assert_equal(a.id.values,b.id.values[k])
    m=masks(b,p)['primary']
    for variant in ['raw','deep','no_imaging','random','net']:
        out+=compute(a,f,apply(p,m,variant)[k],variant=variant)
    for label,kwargs in [('h0.10',dict(h=.1)),('h0.15',dict(h=.15)),('h0.25',dict(h=.25)),
                         ('quadratic',dict(order=2)),('donut',dict(donut=.005))]:
        out+=compute(a,f,apply(p,m,**kwargs)[k],variant=label)
    pd.DataFrame(out).to_csv(OUT/'edge_checks.csv',index=False,float_format='%.12g')


def controls(a,g,q):
    wide=np.ones(len(a),bool)
    f={key:(a[key].values,wide) for key in ('logM','logN','logR','S','z','spec','source',
                                            'guard8','guard30','bcg','richness','zW1','dec')}
    for key in ('cib4','y4','tsznull','cib','cib2','y'):
        r=g[key]
        f[key+'_contrast']=(r[:,0]-r[:,2],wide)
        f[key+'_middle']=(r[:,1]-r[:,2],wide)
        f[key+'_broad']=(r[:,2],wide)
        f[key+'_outer']=(r[:,8],wide)
    for key in ('baseline_main','baseline_wide','baseline_small','baseline_low','baseline_long',
                'polonly_main','tonly_main','curl_main','diff_f150_f090_main','cibdeproj_main'):
        f[key]=(g[key],g[key.rsplit('_',1)[0]+'_mask']>.99)
    f['pass_source']=((g['sources']&g['inpaint']).astype(float),wide)
    res=[]
    for key in ['primary','separated','negative']:
        res+=compute(a,f,q[key],key=key)
    pd.DataFrame(res).to_csv(OUT/'edge_controls.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    a,g,q,k=load()
    f=fields(g)
    primary(a,f,q)
    check(a,f,g,q,k)
    controls(a,g,q)
