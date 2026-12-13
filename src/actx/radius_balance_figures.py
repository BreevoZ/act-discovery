"""Z30b. Coarse matching diagnostics and paired galaxy versus synthetic responses."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,RUST,TEAL,GREY,lookup,legend
from .shell_figures import rows
from .square_figures import interval
from .random_radius_figures import MAPS,LABELS,KEYS


def balance():
    v=read('radius_balance_balance')
    cols=[('area','Area only',RUST,'s'),('environment','Environment',BLUE,'o'),
          ('fine','Fine',TEAL,'^')]
    keys=['z','tile3','weight','core','n8','n12','n16','mid','outer','u8','v8','v12','v16']
    labels=['Redshift','At least three tiles','Catalog weight','Central count',
            'Count to 8','Count to 12','Count to 16','Count 8–12','Count 12–16',
            'Mean projected u at 8','Mean radial v at 8','Mean radial v at 12','Mean radial v at 16']
    ys=np.arange(len(keys))[::-1]
    f,ax=plt.subplots(figsize=(8.7,6.1))
    f.subplots_adjust(left=.278,right=.959,top=.84,bottom=.12)
    legend(f,[part[1:] for part in cols])
    for i,(name,_,color,shape) in enumerate(cols):
        x=[lookup(v,method=name,variable=k).standardized for k in keys]
        ax.scatter(x,ys+.22*(1-i),marker=shape,c=color,s=27,zorder=4,edgecolors='white',linewidths=.35)
    for y in [9.5,4.5]:
        ax.axhline(y,lw=.8,c=GREY,alpha=.35)
    rows(ax,ys,labels,'Real minus random mean   [area-only pooled SD]',
          'Remaining differences in optical properties',(-.78,.62))
    save(f,'radius_balance')


def contrasts():
    t=read('radius_balance_tests')
    t=t[t.survey.eq('difference')&t.width.eq(6)]
    order=[('area_common','Area only'),('environment','Environment'),
           ('environment_minus_area','Change from area only'),('fine','Fine'),
           ('zero','Empty radial core'),('matched','Matched numbers'),
           ('cov_environment','Within environment'),('cov_fine','Within fine cells'),
           ('strict','95%   area only'),('strict_env','95%   environment')]
    ys=[10.5,9.5,8.5,7.,6.,5.,3.5,2.5,1.,0.]
    f,axes=plt.subplots(1,2,figsize=(11.65,6.7))
    f.subplots_adjust(left=.235,right=.98,top=.854,bottom=.103,wspace=.135)
    legend(f,MAPS)
    for j,(ax,(key,title)) in enumerate(zip(axes,KEYS)):
        v=t[t['filter'].eq(key)]
        for y,(name,_) in zip(ys,order):
            for i,(field,(_,c,m)) in enumerate(zip(LABELS,MAPS)):
                val=lookup(v,method=name,field=field)
                interval(ax,y+.15-.3*i,val,c,m)
        rows(ax,ys,[row[-1] if j==0 else '' for row in order],
            r'Alignment difference   [$10^{-9}$ in y]',title)
        for y in [7.75,4.25,1.75]:
            ax.axhline(y,lw=.8,c=GREY,alpha=.35)
    save(f,'radius_contrasts')


if __name__=='__main__':
    balance()
    contrasts()
