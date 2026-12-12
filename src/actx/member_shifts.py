"""Displaced-map control for O in the high-redshift population."""
from .member_maps import inputs
from .mark_shifts import measure,tests
from .fetch import ROOT


if __name__=='__main__':
    a,_,_=inputs()
    src=measure(a.assign(primary=True),stem='member')
    t=tests(src,stem='member')
    t.to_csv(ROOT/'results/member_shifts.csv',index=False,float_format='%.11g')
    print(t.assign(z=t.estimate/t.se).groupby('quantity').z.agg(['min','max','std','mean']))
