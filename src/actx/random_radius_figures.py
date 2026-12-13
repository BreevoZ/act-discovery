"""Z30. Aligned response at data and synthetic centers in the DESI footprint."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,RUST,INK,GREY,lookup,legend
from .shell_figures import rows
from .square_figures import interval

MAPS=[('Ordinary y',BLUE,'o'),('CIB deprojected y',RUST,'s')]
LABELS=['y4','cib4']
KEYS=[('edge','a   Local edge'),('broad','b   Broad contrast')]


def tables():
    t=pd.concat([read('random_radius_'+name+'_tests') for name in ['pilot','replication']])
    return t[t.test.eq('trace')&t.width.eq(6)]


def comparison():
    t=tables()
    f,axes=plt.subplots(1,2,figsize=(11.4,5.25))
    f.subplots_adjust(left=.232,right=.98,top=.81,bottom=.135,wspace=.14)
    legend(f,MAPS)
    positions=[6.,5.,4.,3.,1.,0.]
    data=[('full','galaxy','Real LRG center'),('pilot','joint','Random     pilot'),
          ('complement','joint','Random     remainder'),('full','joint','Random     combined'),
          ('full','galaxy_minus_random','Real minus random'),
          ('full','pilot_minus_complement','Pilot minus remainder')]
    for j,(ax,(key,title)) in enumerate(zip(axes,KEYS)):
        v=t[t['filter'].eq(key)]
        for y,(sample,name,_) in zip(positions,data):
            for i,(field,(_,c,m)) in enumerate(zip(LABELS,MAPS)):
                val=lookup(v,sample=sample,selection=name,field=field)
                interval(ax,y+.145-.29*i,val,c,m)
        rows(ax,positions,[row[-1] if j==0 else '' for row in data],
               r'Mean alignment   [$10^{-9}$ in y]',title)
        ax.axhline(2.,lw=.8,c=GREY,alpha=.35)
        ax.text(.975,.378,'Paired contrasts',transform=ax.transAxes,ha='right',color=GREY,fontsize=9)
    save(f,'random_radius')


def controls():
    t=tables()
    t=t[t['sample'].eq('full')]
    f,axes=plt.subplots(1,2,figsize=(11.5,5.65))
    f.subplots_adjust(left=.242,right=.98,top=.815,bottom=.125,wspace=.15)
    legend(f,MAPS)
    data=[('joint','Main random sample'),('core0','Clear 3′ in redshift slice'),
          ('empty3','Clear 3′ at any distance'),('donor_free','No donor inside aperture'),
          ('weighted','Catalog weights'),('shared','Shared controls'),('mask5','5′ ACT mask')]
    positions=[6.5,5.5,4.5,3.5,2.,1.,0.]
    for j,(ax,(key,title)) in enumerate(zip(axes,KEYS)):
        v=t[t['filter'].eq(key)]
        for y,(name,_) in zip(positions,data):
            for i,(field,(_,c,m)) in enumerate(zip(LABELS,MAPS)):
                val=lookup(v,selection=name,field=field)
                interval(ax,y+.145-.29*i,val,c,m)
        rows(ax,positions,[row[-1] if j==0 else '' for row in data],
               r'Mean alignment   [$10^{-9}$ in y]',title)
        ax.axhline(2.75,lw=.8,c=GREY,alpha=.35)
    save(f,'random_radius_checks')


if __name__=='__main__':
    comparison()
    controls()
