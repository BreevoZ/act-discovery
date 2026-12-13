"""Z30c. Changes in the conditional association and relative contrast uncertainty."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,RUST,GREY,legend,lookup
from .square_figures import interval
from .shell_figures import rows
from .random_radius_figures import KEYS,MAPS,LABELS


def shifts():
    v=read('radius_depth_changes')
    v=v[v.width.eq(6)]
    f,axes=plt.subplots(1,2,figsize=(11.8,6.15))
    f.subplots_adjust(left=.226,right=.98,top=.84,bottom=.115,wspace=.12)
    legend(f,MAPS)
    order=[('area','Area only'),('radial','Depth only'),('environment','Environment'),
           ('both','Both'),('joint','Full calibration'),
           ('environment_avg','Environment change'),('radial_avg','Depth change'),
           ('remaining','Further calibration')]
    ys=[8.,7.,6.,5.,4.,2.,1.,0.]
    for j,(ax,(key,title)) in enumerate(zip(axes,KEYS)):
        t=v[v['filter'].eq(key)]
        for y,(case,_) in zip(ys,order):
            for i,(field,(_,c,m)) in enumerate(zip(LABELS,MAPS)):
                interval(ax,y+.15-.3*i,lookup(t,term=case,field=field),c,m)
        rows(ax,ys,[label if j==0 else '' for _,label in order],
             r'Galaxy minus random, or change   [$10^{-9}$ in y]',title)
        ax.axhline(3.,c=GREY,lw=.8,alpha=.4)
    save(f,'radius_depth')


def sets():
    t=read('radius_depth_relative')
    t=t[t.model.eq('joint')&t.width.eq(6)]
    f,axes=plt.subplots(1,2,figsize=(10.9,4.2))
    f.subplots_adjust(left=.224,right=.976,top=.76,bottom=.167,wspace=.19)
    style=[('Pointwise 95%',BLUE,'o'),('Simultaneous 95%',RUST,'s')]
    legend(f,style)
    ys=[2.,1.,0.]
    for j,(ax,(key,title)) in enumerate(zip(axes,KEYS)):
        for y,field in zip(ys,LABELS+['matched']):
            r=lookup(t,filter=key,field=field)
            if r.set95!='bounded' or r.simultaneous!='bounded':
                raise ArithmeticError('disconnected set')
            for i,(left,right) in enumerate([('left','right'),('lower','upper')]):
                color,m=style[i][1:]
                dx=np.array([[r.ratio-r[left]],[r[right]-r.ratio]])*100.
                ax.errorbar(r.ratio*100.,y+.15-.3*i,xerr=dx,c=color,fmt=m,
                             ms=5,lw=1.35,capsize=2,mec='white',mew=.45,zorder=5)
        rows(ax,ys,['Ordinary y','CIB deprojected y','Matched ACT pairs'] if j==0 else ['']*3,
           'Difference / midpoint   [%]',title)
    save(f,'radius_depth_sets')


if __name__=='__main__':
    shifts()
    sets()
