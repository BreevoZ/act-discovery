"""Z96. Angular and map dependence of the color slope on common support."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_modes_data as d

p,k,b=d.p,d.k,d.b
CASES=['main','ref24','four','no_cluster','small','bright','faint','both','extension','legacy','field','compact']
PRIMARY=['y_triple_low','y_cib_mid','mid_low_y']
SLOTS=['on','ref','pair']


def target(a,z,case):
    if case not in CASES:
        raise ValueError('case')
    positions=np.r_[0,5:9] if case=='ref24' else np.arange(5)
    valid=z['valid'][:,positions[1:]]
    ok=valid.sum(axis=1)>=(4 if case=='four' else 2)
    if case=='no_cluster':
        ok&=a.clean.values
    if case=='small':
        ok&=abs(a.D.values)<.20
    if case in ['bright','faint']:
        ok&=a.F.values>=40. if case=='bright' else a.F.values<40.
    if case=='compact':
        ok&=(a.wide.values<1.07)&(a.p_wide.values<1.10)
    tag=case if case in p.SAMPLES else 'north'
    ok&=p.keep_rows(a,tag,'main')
    sub=a[ok].copy()
    value=b.matched(z['field'][ok][:,positions],valid[ok])
    design=p.designs(sub,tag,'field' if case=='field' else 'main')[0]
    return sub,value,design,tag


def metrics(y):
    if y.ndim!=4 or y.shape[1:]!=(3,4,3):
        raise ValueError('unexpected map shape')
    terms={}
    for j,layer in enumerate(d.d.MAPS):
        for i,band in enumerate(k.BANDS):
            terms[layer+'_'+band]=y[:,:,j,i]
    terms.update(y_triple_low=terms['y4_low']-terms['triple_low'],
                 y_cib_mid=terms['y4_mid']-terms['cib4_mid'],
                 mid_low_y=terms['y4_mid']-terms['y4_low'],
                 mid_low_cib=terms['cib4_mid']-terms['cib4_low'],
                 y_cib_low=terms['y4_low']-terms['cib4_low'],
                 high_mid_y=terms['y4_high']-terms['y4_mid'])
    return np.stack(list(terms.values()),axis=2),list(terms)


def fit(x,cell,y,region,tag):
    h=p.m.moments(x,y.reshape(len(y),-1),cell,region)
    if tag=='legacy':
        p.m.absorb_flag(h,x,cell,region,10)
    p.m.absorb_flag(h,x,cell,region,9)
    coef=h.solve(list(range(x.shape[1])))[:,0].reshape(-1,*y.shape[1:])
    np.testing.assert_allclose(coef[:,0]-coef[:,1],coef[:,2],atol=1.e-8)
    return coef,h.groups


def estimate(out,a,z,case):
    sub,values,design,tag=target(a,z,case)
    y,names=metrics(values)
    for axis in (['high','low','middle'] if case=='main' else ['high']):
        x,cell=design[axis]
        meta=dict(case=case,n=len(x),pivot=axis)
        grid=[]
        for width,offset in b.s.GRID:
            region=b.s.s.region(sub.ra.values,width,offset)
            coef,groups=fit(x,cell,y,region,tag)
            if (width,offset)==b.s.GRID[0]:
                direct,info=p.influence(sub,x,cell,y.reshape(len(y),-1))
                np.testing.assert_allclose(coef[0].ravel(),direct,atol=1.e-8)
                out['support'].append(dict(**meta,mean_flux=sub.F.mean(),cells=len(np.unique(cell)),
                    regions=len(groups),**info))
            n=len(groups)
            se=coef[1:].std(axis=0)*np.sqrt(n-1.)
            crit=t.isf(.05/6.,n-1)
            for j,name in enumerate(names):
                if case!='main' and name not in PRIMARY+['y4_low','y4_mid','cib4_mid','triple_low']:
                    continue
                for i,slot in enumerate(SLOTS):
                    if i!=2 and not (axis=='high' and case=='main'):
                        continue
                    v=coef[:,i,j]
                    sigma=se[i,j]
                    rec=dict(**meta,term=name,slot=slot,width=width,offset=offset,regions=n)
                    grid.append(dict(**rec,value=v[0],se=sigma,low=v[0]-crit*sigma,
                                  high=v[0]+crit*sigma,min_delete=v[1:].min(),max_delete=v[1:].max()))
                    if case=='main' and axis=='high' and slot=='pair':
                        out['delete'].extend(dict(**rec,region=g,value=e)
                                              for g,e in zip(groups,v[1:],strict=True))
        out['grid'].extend(q for q in grid if case=='main' and q['slot']=='pair')
        for (term,slot),v in pd.DataFrame(grid).groupby(['term','slot'],sort=False):
            primary=int(case=='main' and axis=='high' and slot=='pair' and term in PRIMARY)
            t0=v.iloc[0]
            out['main'].append(dict(**meta,term=term,slot=slot,primary=primary,
                  value=t0.value,se=t0.se,max_se=v.se.max(),minimum=v.regions.min(),
                  low=v.low.min(),high=v.high.max(),min_delete=v.min_delete.min(),max_delete=v.max_delete.max()))


def run():
    a,z=d.collect()
    out={key:[] for key in ['main','support','grid','delete']}
    for case in CASES:
        estimate(out,a,z,case)
        print(case,'complete',flush=True)
    for key,rows in out.items():
        k.write(key,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
