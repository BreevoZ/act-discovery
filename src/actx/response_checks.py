"""T. Empirical limitations, pressure foregrounds, geometry and covariance choices."""
import numpy as np
import pandas as pd
from .response_analysis import Experiment,report,rank_table,OUT
from .response_stats import fits,validation,jackcov
from .measure import held_out
from .cap_mask import good_caps
from .response_rank import test_rank


def variants(e):
    g,a=e.maps,e.a
    z=np.floor(20*a.z.values+1.e-7).astype(int).clip(8,21)
    z1=z//2
    yield 'default',{}
    yield 'wide_grid',dict(width=12.)
    yield 'shift_grid',dict(offset=3.)
    yield 'fine_grid',dict(width=3.)
    yield 'fine_z',dict(stratum=z*100+10*a.source.values+a.spec.values)
    yield 'redshift',dict(stratum=z1)
    yield 'overall',dict(stratum=0*z1)
    for key,sel in [('strict',(a.guard8>=.8)&(a.guard30>=.85)),('low_z',a.z<=.7),
                    ('high_z',a.z>.7),('spec',a.spec==1),('photo',a.spec==0),
                    ('i',a.source==1),('no_i',a.source==2),('central',a.match),
                    ('exact',a.match&(a.d1<.25)&(abs(a.z-a.zs)<.002*(1.+a.zs))),
                    ('M_lt_1',a.mass<1.),('M_ge_1',a.mass>=1.),
                    ('ratio70',a.ratio<=.7),('ratio75',a.ratio<=.75),
                    ('strict_k',g['mask_60']>.99),('common',g['baseline_mask']>.99),
                    ('source17',g['sources']&g['inpaint'])]:
        yield key,dict(subset=sel)
    clean={}
    for r in [1.,3.,8.]:
        # P4 confirmed that the mask pixels are the complement of DR6.02's flags.
        keep=np.ones(len(a),bool)
        for key in ['sources','inpaint']:
            keep&=good_caps(key,a.ra.values,a.dec.values,r)
        clean[int(r)]=keep
        yield 'source'+str(int(r)),dict(subset=keep)
    for label,kw in [('raw',dict(scheme='raw')),('no_imaging',dict(scheme='no_imaging')),
                     ('deep',dict(scheme='deep')),('random',dict(scheme='random')),
                     ('net',dict(scheme='net')),('front',dict(key='front')),('back',dict(key='back')),
                     ('tight',dict(key='tight')),('remote',dict(key='remote')),('broad',dict(key='primary')),
                     ('narrow',dict(hx=.10,hq=.05)),('medium',dict(hx=.15,hq=.075)),
                     ('donut',dict(donut=.005)),('quadratic',dict(order=2)),
                     ('large',dict(hx=.24,hq=.15))]:
        yield label,dict(edge=e.alternate(**kw))
    p=e.p
    za=e.parent.ref.values[p['i']]
    u=abs((p['z']-za)/(1.+za))
    yield 'separation02',dict(edge=e.alternate(key=(u>=.02)&(u<.05)))
    yield 'separation01_02',dict(edge=e.alternate(key=(u>=.01)&(u<.02)))


def skies(e):
    a,g=e.a,e.maps
    k=np.ones(len(a),bool)
    for key in ['cib4','y4','cib','cib2','y','tsznull']:
        v=g[key]
        mask=(k if key in ('cib4','y4','tsznull') else g['mask'])
        yield 'y',key+'_core',(v[:,0]-v[:,2],mask)
        yield 'y',key+'_mid',(v[:,1]-v[:,2],mask)
        yield 'y',key+'_outer',(v[:,8],mask)
    for key in ['baseline_wide','baseline_small','baseline_low','baseline_long',
                'polonly_main','tonly_main','curl_main','diff_f150_f090_main','cibdeproj_main']:
        yield 'k',key,(g[key],g[key.rsplit('_',1)[0]+'_mask']>.99)
    for m in ['y','k']:
        v,mask=e.fields[m]
        for pct in [.001,.01]:
            lim=np.quantile(v[e.keep&mask],[pct,1.-pct])
            yield m,'winsor'+str(pct),(np.clip(v,*lim),mask)


def assess(t):
    q=rank_table(t,False)[0]
    h=test_rank(t.cov[:-3,-2:],t.scores[:,:-3,-2:])
    out=dict(n=t.N,blocks=t.G,rank=q['q_low'],gap=q['gap'],p=q['p'],edges=h['q_low'],p_edges=h['p'])
    try:
        f=report(t,full=False)
    except ValueError as exc:
        if 'support' not in str(exc):
            raise
        # Some sparse strata lose all test or train observations in a deletion.
        try:
            f=report(t,validation_set=False,full=False)
        except ValueError:
            return out
    for v in f:
        label=v['fit']+'_'+v['model']+'_'
        for key in ['fraction','risk_fraction','risk_fraction_se','x','x_se','q','q_se','y','y_se']:
            out[label+key]=v[key]
    return out


def increment(e):
    out=[]
    for m in ['y','k']:
        t3,t4=[e.groups(m,d=d) for d in [3,4]]
        np.testing.assert_equal(t3.blocks,t4.blocks)
        fold=held_out(t3.blocks)
        v3,v4=[validation(t,fold)[2] for t in [t3,t4]]
        for first,model,second in [(v3,'free','free'),(v3,'both','both'),
                                  (v4,'free','both'),(v4,'M','both'),(v4,'N','both'),
                                  (v4,'M','free'),(v4,'N','free')]:
            one=first[model]
            two=v4[second]
            d1=3 if first is v3 else 4
            change=(two['gain']-one['gain'])/one['baseline']
            se=np.sqrt(jackcov(change)[0,0])
            info=dict(field=m,d1=d1,first=model,second=second,gain=change[0],se=se,t=change[0]/se)
            for key in ['x','q']:
                leakage=[]
                for v in [one,two]:
                    leakage.append(v['cov_'+key]/np.sqrt(v['variance']))
                z=leakage[1]-leakage[0]
                info['delta_'+key]=z[0]
                info['se_'+key]=np.sqrt(jackcov(z)[0,0])
            out.append(info)
    return pd.DataFrame(out)


def main():
    e=Experiment(store=True)
    results=[]
    def record(name,m,**kw):
        t=e.groups(field=kw.pop('field',m),d=4,**kw)
        f=assess(t)
        print(m,name,t.N,round(f['rank'],3),round(f.get('transfer_both_risk_fraction',np.nan)*1000,3),flush=True)
        results.append(dict(field=m,variant=name,**f))
    for name,opt in variants(e):
        for m in ['y','k']:
            record(name,m,**opt)
    for m,name,field in skies(e):
        record(name,m,field=field)
    pd.DataFrame(results).to_csv(OUT/'response_checks.csv',index=False,float_format='%.12g')
    d=increment(e)
    print(d.round(6).to_string(index=False))
    d.to_csv(OUT/'response_increment.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

