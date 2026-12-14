"""Z35. Which changes survive noise in the reference and the fitted pixel gain?"""
import numpy as np
import pandas as pd
from . import thin_measure as a,member_share as share
from .compact import write_csv

t,s=a.t,a.s
gr=share.m


def pack(x):
    return np.concatenate([x.value[None],x.score],axis=0)


def fractions(p,rates):
    full=None
    for rate in rates:
        results,_=t.diagnose(p,rate)
        q={k:pack(v) for k,v in results.items()}
        if full is None:
            if rate!=1.:
                raise ValueError('baseline')
            full=q
            terms=[('neighbor',q['neighbor'],q['shared']),
                  ('neighbor_observed',q['neighbor'],q['observed']),
                  ('distinct',q['distinct'],q['shared'])]
        else:
            terms=[('shared',q['shared'],full['shared']),
                   ('independent',q['independent'],full['shared']),
                   ('offset',q['both']*t.extra(rate),full['shared']-q['independent']),
                   ('gain',q['gain'][:,None],full['gain'][:,None])]
        for width,off,label in gr.labels(p.problem.block):
            for key,x,y in terms:
                u,v=gr.rebin(x,label),gr.rebin(y,label)
                for j,case in enumerate(t.m.CASES if x.shape[1]>1 else ['pixels']):
                    if j and width!=6:
                        continue
                    for field in s.PRIMARY:
                        i=a.NAMES.index(field)
                        yield dict(term=key,p=rate,case=case,field=field,width=width,offset=off,
                                  **share.ratio(u[:,j,i],v[:,j,i]))


def run():
    ref,z=t.m.collect()
    rows=[]
    for key,rates in [('base',a.RATES[::-1]),('short',[1.,.5])]:
        for term in fractions(t.prepare(ref,z,key),rates):
            rows.append(dict(model=key,**term))
    table=pd.DataFrame(rows)
    print(table.query("model=='base' and field=='y4' and width==6 and p in [1.,.5,.2]")[
           lambda q:q['case'].isin(['main','pixels'])][
            ['term','p','share','se','interval','lower','upper']].to_string(index=False))
    write_csv(s.OUT/'thin_ratios.csv',table)


if __name__=='__main__':
    run()
