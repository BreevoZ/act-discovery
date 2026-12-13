"""Z27. Area, redshift and angular dependence of neighbor selection."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from .completeness_figures import read,save,BLUE,RUST,INK,GREY,lookup,legend
from .rank_figures import cross
from .shell_figures import rows
from .square_figures import interval,SURVEY,TAGS

TAGS=TAGS[:2]
SURVEY=SURVEY[:2]


def benchmark():
    t=read('cylinder_benchmark')
    t=t[(t.lo==3)&(t.hi==np.inf)]
    f,axes=plt.subplots(1,2,figsize=(10.,4.35),sharey=True)
    f.subplots_adjust(left=.085,right=.98,top=.79,bottom=.18,wspace=.13)
    x=(np.arange(10)+.5)/10.
    for j,(ax,tag) in enumerate(zip(axes,TAGS)):
        color=SURVEY[j][1]
        z=t[t.survey.eq(tag)].set_index('band').loc[[f'bin{i}' for i in range(10)]]
        cross(ax,False)
        ax.axvspan(.2,.8,fc=GREY,alpha=.08)
        ax.plot(x,z.expected,c=INK,ls='--',lw=1.5,label='Tilted reference')
        ax.errorbar(x,z.cross,yerr=student.ppf(.975,z.areas-1)*z.cross_se,fmt='o-',c=color,
                    lw=1.4,ms=4.8,capsize=2,label='Observed')
        ax.set_title(SURVEY[j][0],loc='left')
        ax.set_xlabel('Area fraction  $u$',labelpad=6)
        ax.set_xlim(0.,1.)
    axes[0].set_ylabel('Cross moment with U',labelpad=6)
    axes[0].legend(loc='upper center')
    save(f,'radial_benchmark')


def profile():
    t=read('cylinder_bands')
    t=t[(t.width==6)&(t.term=='U')&(t.model=='main')]
    f,axes=plt.subplots(1,2,figsize=(10.6,4.2),sharey=True)
    f.subplots_adjust(left=.09,right=.975,top=.76,bottom=.18,wspace=.14)
    styles=[('Redshift match',BLUE,'o'),('No redshift match',RUST,'s')]
    legend(f,styles)
    x=(np.arange(12)+.5)/10.
    for ax,tag,survey in zip(axes,TAGS,SURVEY):
        q=t[t.survey.eq(tag)]
        cross(ax,False)
        ax.axvspan(.2,.8,color=GREY,alpha=.08)
        ax.axvline(1.,lw=1.,color=GREY,ls='--')
        for j,(key,(_,col,mark)) in enumerate(zip(['matched','other'],styles)):
            z=q[q.tracer.eq(key)].set_index('band').loc[[f'bin{i}' for i in range(12)]]
            val=z.value*1000.
            hw=1000.*student.ppf(.975,z.groups-1)*z.se
            ax.plot(x+(j-.5)*.018,val,c=col,alpha=.48,lw=1.15)
            ax.errorbar(x+(j-.5)*.018,val,yerr=hw,fmt=mark,c=col,lw=1.,capsize=2.,ms=4.)
        ax.set_xlabel(r'Area fraction  $u$   (optical edge at 1)',labelpad=7)
        ax.set_title(survey[0],loc='left',pad=9)
        ax.set_xlim(0.,1.2)
    axes[0].set_ylabel('ACT pairs per 1,000 per U',labelpad=6)
    save(f,'radial_profile')


def north():
    t=read('cylinder_north_sources')
    f,axes=plt.subplots(2,2,figsize=(10.45,6.18),gridspec_kw={'height_ratios':[5,2.25]})
    f.subplots_adjust(left=.16,right=.975,top=.845,bottom=.11,wspace=.20,hspace=.84)
    legend(f,SURVEY)
    labels=['Best redshift','Joint counts','Photometric','No match in z','All angular','Best redshift','Photometric']
    cases=[('best','main'),('best','joint'),('photo','main'),('other','main'),('angular','main'),
           ('best','main'),('photo','main')]
    for j,key in enumerate(['middle','difference']):
        for h,(mode,which) in enumerate([('pairs',range(5)),('unit',range(5,7))]):
            ax=axes[h,j]
            ys=np.arange(len(which))[::-1]
            for i,y in zip(which,ys):
                tracer,model=cases[i]
                for g,(tag,(_,col,mark)) in enumerate(zip(TAGS,SURVEY)):
                    z=lookup(t,tracer=tracer,model=model,band=key,weight=mode,survey=tag)
                    interval(ax,y+.17-.34*g,z,col,mark,scale=1.e3 if h==0 else 1.e6)
            title='abcd'[h*2+j]+'   '+['Middle','Middle minus edges'][j]
            unit=['X-ray pairs per 1,000 per U','Shared systems per million per U'][h]
            rows(ax,ys,[labels[i] if j==0 else '' for i in which],unit,title)
    save(f,'radial_north')


def rotations():
    t=read('bearing_angles')
    t=t[t.term.eq('U')&t.field.eq('unlinked')]
    f,axes=plt.subplots(2,2,figsize=(10.9,6.48),sharey=True,sharex=True)
    f.subplots_adjust(left=.09,right=.975,top=.89,bottom=.14,wspace=.12,hspace=.31)
    for j,(tag,(name,col,mark)) in enumerate(zip(TAGS,SURVEY)):
        for h,key in enumerate(['usual','strict']):
            ax=axes[h,j]
            z=t[t.survey.eq(tag)&t['mask'].eq(key)].sort_values('angle')
            if len(z)!=48:
                raise ValueError('angular coverage')
            x=z.angle.values
            val=1000.*z.change.values
            se=1000.*z.change_se.values
            cross(ax,False)
            ax.plot(x,val,c=col,lw=1.,alpha=.77)
            ax.errorbar(x,val,yerr=se,fmt=mark,ms=3.3,c=col,ecolor=col,lw=.65,alpha=.72)
            ax.scatter(x[::24],val[::24],fc=INK,ec='white',s=39,lw=.65,zorder=5)
            ax.set_xticks(np.arange(0,361,60))
            ax.set_xlim(-6.,361.)
            ax.set_title(name+'    '+('Ordinary' if h==0 else 'Strict')+' mask',loc='left',pad=8)
            if h==1:
                ax.set_xlabel('Rotation angle   [degrees]',labelpad=6)
            if j==0:
                ax.set_ylabel('Change per 1,000 per U',labelpad=6)
    save(f,'radial_rotation')


if __name__=='__main__':
    for plot in (benchmark,profile,north,rotations):
        plot()
