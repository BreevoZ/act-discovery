"""Z107. Rebuild all local means after each reference and target deletion."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_axis_split as a


def blocks(w,p,h,y,code):
    n,point=a.fit(w,p,h,y,code)
    grid=[]
    deletes=[]
    for kind,width,phase,region in a.t.blocks(w):
        tag=dict(kind=kind,width=width,phase=phase)
        ids=np.unique(region)
        trials=[]
        for reg in ids:
            keep=region!=reg
            count,estimate=a.fit(w,p,h,y,code,keep)
            trials.append(estimate)
            deletes.append(dict(**tag,reg=reg,n=keep.sum(),pairs=count,
                                **dict(zip(a.TERMS,estimate,strict=True))))
        matrix=np.stack(trials)
        se=matrix.std(axis=0)*np.sqrt(len(ids)-1)
        half=t.isf(.0125,len(ids)-1)*se
        for j,key in enumerate(a.TERMS):
            grid.append(dict(**tag,regions=len(ids),term=key,pairs=n,value=point[j],
                      se=se[j],low=point[j]-half[j],high=point[j]+half[j],
                      min_delete=matrix[:,j].min(),max_delete=matrix[:,j].max()))
        print(kind,width,phase,len(ids),np.round(half[:3],5),flush=True)
    return pd.DataFrame(grid),deletes


def run():
    w=a.d.select(a.d.population(),'main')
    code=a.folds(w)
    y=np.exp(2.j*np.deg2rad(w.pa.values))
    p=a.Geometry.from_pairs(a.d.pairs(w))
    grid,deletes=blocks(w,p,a.kernel(w),y,code)
    rows=[]
    for term,h in grid.groupby('term',sort=False):
        k=h.iloc[0]
        rows.append(dict(term=term,primary=int(term in ['upper_margin','lower_margin']),
             value=k.value,se=k.se,max_se=h.se.max(),low=h.low.min(),high=h.high.max(),
             min_delete=h.min_delete.min(),max_delete=h.max_delete.max()))
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    for name,tab in [('main',rows),('grid',grid),('delete',deletes)]:
        a.d.write('split_'+name,tab)


if __name__=='__main__':
    run()
