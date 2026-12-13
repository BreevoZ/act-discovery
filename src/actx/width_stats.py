"""Z12. Galaxy-centered response to one core-to-wing exchange."""
import numpy as np
import pandas as pd
from . import width_moments as w,companion
from .compact import write_csv
from .inference import holm
cm=w.cm
OUT=w.w.OUT
P=w.w.PRIMARY
T='tsznull_2.1'


def classify(label,field):
    if label=='main' and field==P:
        return 'primary'
    if (label,field) in [('main',T),('far',P)]:
        return 'control'
    return 'diagnostic'


def report(items):
    rows,counts,geo,cells,contrast=[],[],[],[],[]
    for (tag,variant),(e,n,metadata) in items.items():
        keys=dict(tag=tag,variant=variant)
        counts.append(dict(**keys,regions=len(n),**metadata))
        for v in cm.describe(e,keys):
            v['family']=classify(variant,v['quantity'])
            if v['quantity'] in (P,T):
                v['sign_p']=metadata['signed' if v['quantity']==P else 'null_temp']
            rows.append(v)
        if variant in ['main','wide','outside','far','strict','one','many']:
            geo.extend(cm.describe(e.subset([P,T]),keys,True))
        for name in [P,T]:
            j=e.names.index(name)
            for i,b in enumerate(e.block):
                cells.append(dict(**keys,field=name,block=b,n=int(n[i]),
                         influence=e.score[i,j],deleted=e.deleted[i,j]))
        if variant!='main':
            f=items[tag,'main'][0]
            d=companion.diff(e.subset([P]),f.subset([P]))
            contrast.extend(cm.describe(d,dict(tag=tag,first=variant,second='main')))
        else:
            for name in ['intercept_only','clip']:
                d=companion.diff(e.subset([name]),e.subset([P]))
                contrast.extend(cm.describe(d,dict(tag=tag,first=name,second='main')))
    for tag in w.w.LIMITS:
        x,y=[items[tag,k][0].subset([P]) for k in ('many','one')]
        contrast.extend(cm.describe(companion.diff(x,y),dict(tag=tag,first='many',second='one')))
    t=pd.DataFrame(rows)
    for family,num in [('primary',3),('control',6)]:
        j=t.family==family
        if j.sum()!=num or not np.isfinite(t.loc[j,'p']).all():
            raise ValueError('width test family')
        t.loc[j,'adjusted']=holm(t.loc[j,'p'].values)
    for name,tab in [('values',t),('counts',counts),('geography',geo),
                     ('regions',cells),('differences',contrast)]:
        write_csv(OUT/f'width_{name}.csv',pd.DataFrame(tab))
    print(t.loc[t.adjusted.notna(),['tag','variant','quantity','value','se','t','p',
                                     'adjusted','sign_p','jack_se']].to_string(index=False))


if __name__=='__main__':
    report(w.run())
