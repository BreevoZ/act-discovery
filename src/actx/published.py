"""Use the journal definition of r1. Keep the original M2b and S1–S4 results unchanged."""
from time import monotonic
import numpy as np
import pandas as pd
from .initial_pairs import E
from .pivotal import contrast,masks,apply
from .pivotal_analysis import OUT,selections,SELECT,PATH,holm,fraction,diff
from .pivotal_pairs import inputs
from .count_bound import bound
from .edge_inference import ratio_info,evaluation,resample
from .edge_maps import read
from .edge_analysis import fields
from .projected import subset,edges,compute
from .transport import assemble,simultaneous
from .radius_test import window_suite
from .aperture_pairs import read as wh_pairs
from .surroundings import wh_table


def revised(a):
    b=a.copy()
    b['ratio']=a.r500*E(a.z)**(2./3.)
    b['selected']=b.ratio<=.80
    assert not (b.selected&~a.selected).any()
    assert (b.ratio[b.selected]*1.25<=1.).all()
    return b


def m2():
    w=wh_table()
    p=wh_pairs(w)
    # The published radius is always smaller. The parent list from the larger aperture
    # includes all pairs needed here, up to 1.4 + .12, below its original 1.65 cutoff.
    for col,key in [('x','i'),('other_x','j')]:
        p[col]*=E(w.z.values[p[key].values])**(1./3.)
    jump,hist=window_suite(p,w)
    log=jump[(jump.variant=='primary')&(jump.mark=='log_count')]
    print('M2b',log.round(5).to_string(index=False),flush=True)
    jump.to_csv(OUT/'published_m2.csv',index=False,float_format='%.12g')
    hist.to_csv(OUT/'published_hist.csv',index=False,float_format='%.12g')


def save(t,key,cols=None,adjust=True):
    df=pd.DataFrame(t)
    if adjust:
        df['holm_4']=holm(df.p)
        assert len(df)==4
    if cols:
        print(key,df[cols].round(6).to_string(index=False),flush=True)
    df.to_csv(OUT/('published_'+key+'.csv'),index=False,float_format='%.12g')


def core(a,q):
    measures=[]
    tests=[]
    shares=[]
    for th in SELECT:
        for key in ['primary','separated']:
            k=selections(a,key,th)
            measures.append(dict(window=key,threshold=th,**contrast(a,q[key],k)))
            tests.append(dict(window=key,**bound(a,q[key],k,th)))
        k=selections(a,'separated',th)
        for label,s in [('base',k),('wh_spec',k&(a.spec.values==1)),('lrg_only',k&(a.spec.values==0)),
                        ('agree',k&a.match.values&(abs(a.zs.values-a.z.values)/(1.+a.zs.values)<.002)),
                        ('hi_z',k&(a.z.values>.7)),('low_z',k&(a.z.values<=.7))]:
            shares.append(dict(threshold=th,sample=label,n=s.sum(),
                **fraction(a,diff(q['separated']),diff(q['precise']),s)))
    save(measures,'edge',['threshold','window','n','estimate','se','t'])
    save(tests,'bound',['threshold','window','remainder','se','t','ratio','left','right'])
    save(shares,'shares',['threshold','sample','n','ratio','ratio_lo','ratio_hi'],False)


def act(a,q):
    idx,g=read(a)
    b=a.iloc[idx].reset_index(drop=True)
    d=[]
    f=fields(g)
    for th in SELECT:
        for name,(y,keep) in f.items():
            v=ratio_info(b,y,q['primary'][idx],keep&selections(b,'primary',th))
            d.append(dict(threshold=th,field=name,**evaluation(v),**resample(v)))
    save(d,'act',['threshold','field','n','average','change','change_lo','change_hi','t','holm_4'])


def joint(a,q):
    d,z=assemble(a,{key:q[key] for key in ('primary','separated')})
    df=simultaneous(d,z)
    best=df.groupby(['window','model','m','amount']).t.idxmax()
    peak=df.loc[best]
    peak.to_csv(OUT/'published_max.csv',index=False,float_format='%.12g')
    df.to_csv(OUT/'published_transport.csv',index=False,float_format='%.12g')
    print('family',len(df),df.critical.iloc[0],flush=True)


def background(a,p):
    u=subset(p,.74,1.26)
    f=edges(u,a.ref.values)
    rows=[]
    for th in SELECT:
        rows+=compute(a,f,selections(a,'separated',th),f'N{th}')
    save(rows,'projected',adjust=False)
    rows=[]
    b=masks(a,u)
    for key in ['primary','separated','remote','negative']:
        for tag,options in [('base',{}),('narrow',dict(h=.1)),('raw',dict(variant='raw')),
                            ('quadratic',dict(order=2)),('donut',dict(donut=.005)),('net',dict(variant='net')),
                            ('random',dict(variant='random')),('deep',dict(variant='deep'))]:
            rows.append(dict(window=key,variant=tag,**contrast(a,apply(u,b[key],**options),selections(a,key,6))))
    save(rows,'checks',adjust=False)


def main():
    t=monotonic()
    orig,p=inputs()
    a=revised(orig)
    with np.load(PATH) as z:
        np.testing.assert_equal(a.id.values,z['ids'])
        q={key:z[key] for key in z.files if key!='ids'}
    flow=[]
    for key,mask in [('base',orig.selected),('remaining',a.selected),('removed',orig.selected&~a.selected)]:
        x=a.loc[mask]
        flow.append(dict(group=key,n=len(x),n_overlap=(x.ratio*1.2>1.).sum(),
                         ratio_max=x.ratio.max(),z=x.z.mean(),mass=x.mass.mean()))
    print(pd.DataFrame(flow).round(5),flush=True)
    save(flow,'flow',adjust=False)
    core(a,q)
    act(a,q)
    joint(a,q)
    background(a,p)
    del a,q,orig,p
    m2()
    print('seconds',round(monotonic()-t,1),flush=True)


if __name__=='__main__':
    main()
