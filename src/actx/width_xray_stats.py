"""Z12b binary outcomes, match support, deletions and family errors."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import width_xray as x
from .inference import holm
from .compact import write_csv


def family(place,variant,field):
    if place=='north':
        if variant=='main' and field=='any3':
            return 'prediction'
        if (variant,field) in [('main','shifted'),('far','any3')]:
            return 'control'
    return 'diagnostic'


def table(data):
    totals,values,geo,cells=[],[],[],[]
    for (tag,place,variant),(e,n,inc,p,metrics) in data.items():
        keys=dict(tag=tag,place=place,variant=variant)
        totals.append(dict(**keys,regions=len(n),**metrics))
        for row in x.cm.describe(e,keys):
            name=row['quantity']
            j=e.names.index(name)
            row.update(family=family(place,variant,name),incidence=inc[j]/metrics['eligible'],
                       matches=inc[j],sign_p=p[j],
                       measured=bool(inc[j]>0 and row['se']>0 and np.isfinite(row['p'])))
            values.append(row)
        if variant in ('main','far'):
            geo.extend(x.cm.describe(e.subset(['any3','best']),keys,True))
            for j,b in enumerate(e.block):
                cells.append(dict(**keys,block=b,n=int(n[j]),influence=e.score[j,0],
                                  deleted=e.deleted[j,0]))
    v=pd.DataFrame(values)
    for name,count in [('prediction',3),('control',6)]:
        sel=v.family==name
        if sel.sum()!=count:
            raise ValueError('wrong family')
        # Keep an uninformative test in the family as p=1 if no outcome varies.
        tail=(student.sf(v.loc[sel,'t'],v.loc[sel,'df']) if name=='prediction'
              else v.loc[sel,'p'].values)
        good=v.loc[sel,'measured'].values
        v.loc[sel,'tail']=np.where(good,tail,np.nan)
        v.loc[sel,'adjusted']=holm(np.where(good,tail,1.))
    for label,t in [('counts',totals),('values',v),('geography',geo),('regions',cells)]:
        write_csv(x.OUT/f'width_xray_{label}.csv',pd.DataFrame(t))
    print(v.loc[v.family!='diagnostic',['tag','variant','quantity','regions','matches',
             'incidence','value','se','t','adjusted','sign_p']].to_string(index=False))


if __name__=='__main__':
    table(x.run())
