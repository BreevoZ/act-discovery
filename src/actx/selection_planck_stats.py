"""Z5a. Regional tests and joint translated-sky diagnostic in the external footprint."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import selection_planck as p, local_response as lr, dipole_regions as r
from .shift_stream import max_test
from .compact import write_csv
from .inference import holm

FIELDS=p.SCIENCE+['MV_plus_mf','MV_minus_mf','MV_center']


def joint(t):
    d=t[(t.part=='all')&(t.scheme=='exact')].copy()
    base=np.unique(d.block)
    shifts=[]
    paired={}
    for (tag,shift),f in d.groupby(['survey','shift']):
        if len(f)<3 or f.block.duplicated().any():
            raise ValueError('invalid external footprint')
        y,s,j=r.location(f[['MV_low']].values,f.n)
        z=np.zeros(len(base))
        z[np.searchsorted(base,f.block.values)]=s[:,0]
        if not shift:
            paired[tag]=y[0],z
            continue
        sigma=np.linalg.norm(z)*np.sqrt(len(f)/(len(f)-1))
        shifts.append((dict(survey=tag,shift=shift,n=f.n.sum(),regions=len(f),
                             value=y[0],se=sigma,t=y[0]/sigma),z/sigma))
    if len(shifts)!=16:
        raise ValueError('incomplete shift test')
    table=pd.DataFrame([item[0] for item in shifts])
    v=np.column_stack([item[1] for item in shifts])
    table['adjusted'],q=max_test(v,table.t.values,p.BOOT,seed=93261)
    for name,val in zip(['q50','q90','q95','q99'],q):
        table[name]=val
    a,h=paired['elg'];b,s=paired['lrg']
    take=np.isin(base,d[d['shift']==0].block)
    delta=pd.DataFrame(r.measure(dict(survey='elg_minus_lrg'),['MV_low'],np.array([a-b]),
                     (h-s)[take,None],base[take]))
    return table,delta


def analysis(data):
    central=data[data['shift']==0]
    if not np.isfinite(central[FIELDS].values).all():
        raise ValueError('bad external map value')
    table=pd.DataFrame(lr.estimate(central,FIELDS,['MV_low','MV_long','PP_low','TT_low']))
    sel=((table.width==6)&(table.part=='all')&(table.contrast=='exact')&(table.field=='MV_low'))
    if sel.sum()!=2:
        raise ValueError('external hypotheses')
    table.loc[sel,'tail']=student.sf(table.t[sel],table.regions[sel]-1)
    table.loc[sel,'holm']=holm(table['tail'][sel])
    shift,delta=joint(data)
    return table,shift,delta


def main():
    data=p.run()
    table,shift,delta=analysis(data)
    print(table.loc[table.holm.notna()].to_string(index=False))
    print('maximum translated',np.max(abs(shift.t)),shift.adjusted.min())
    write_csv(p.OUT/'selection_planck.csv',table)
    write_csv(p.OUT/'selection_shift.csv',shift)
    write_csv(p.OUT/'selection_difference.csv',delta)
    cells=data[(data['shift']==0)&(data.part=='all')&(data.scheme.isin(['unit','exact','published']))]
    write_csv(p.OUT/'selection_cells.csv',cells)


if __name__=='__main__':
    main()
