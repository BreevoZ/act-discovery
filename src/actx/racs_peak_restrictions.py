"""Z112. Refit under footprint restrictions, cut changes and a displaced control."""
import numpy as np
import pandas as pd
from . import racs_peak_checks as q


def run():
    w=q.changed_radii(q.a.collect(True))
    out=[]
    masks=dict(narrow=w.wide<1.07,clean_mid=(w.mid_sep<=3.)&(w.mid_flag==0)&(w.mid_code=='S'),
               regular=abs(w.K)<=.15,high_snr=w.snr1>=80.,
               not_other=~(w.at20|(w.spt&(w.spt_sync_on==1.))))
    for area in ['north','south']:
        use=w[area]
        sel=w.loc[use,['match20','act_site_on','match60']].values
        if (np.diff(sel,axis=1)<0.).any():
            raise ValueError('radii')
        for key,k in masks.items():
            out.append(dict(area=area,case=key,n=(k&use).sum(),lost=(~k&use).sum(),
                            hits=w.act_site_on[k&use].sum(),missed=w.act_site_on[~k&use].sum()))
    tasks=[(area,case) for case in q.RARE for area in ['north','south']]
    q.batch(w,tasks,'subsets_')
    risks=pd.read_csv(q.a.ROOT/'results/racs_peak_subsets_fold.csv')
    z=risks[(risks.fold==-1)&(risks.band=='all')&(risks.model=='total')]
    for row in out:
        v=z[(z.area==row['area'])&(z.case==row['case'])]
        if v.n.item()!=row['n'] or v.events.item()!=row['hits']:
            raise ValueError('restriction disagreement')
    q.a.write('cuts',out)


if __name__=='__main__':
    run()
