"""Z53–54. Count-direction contrasts, transitions in temperature and common corners."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup
from .microwave_center_figures import TAGS,canvas,paired
from .registration_diagnostics import forest


def curves(ax,x,y,se,col,label,style='-',width=1.96):
    ax.fill_between(x,y-width*se,y+width*se,fc=col,alpha=.115)
    ax.plot(x,y,style,c=col,lw=1.8,label=label)


def direction():
    fig,(a,b,c,d)=canvas()
    t=read('microwave_orientation_curves')
    for (tag,_,_),ax,panel in zip(TAGS,[a,b],['a','b']):
        v=t[(t.tag==tag)&(t.axis=='both')&(t.trial>=-4.5)&(t.group=='miss')]
        ax.axhline(0.,c=GREY,lw=.8)
        ax.axvline(0.,c=GREY,ls='--',lw=.8)
        for key,color,label in [('favored',TEAL,'Favored sign'),('other',RUST,'Other sign')]:
            z=v[v.feature==key].sort_values('trial')
            curves(ax,z.trial,z.value,z.se,color,label)
        ax.set_title(panel+'   '+tag.upper()+' area without a match',loc='left',pad=10)
        ax.set(xlabel='Coordinate shift   [arcsec]',ylabel='Directed T slope   [μK / arcmin]',
               xlim=(-4.6,15.2),xticks=[-3,0,3,6,9,12,15],ylim=(-10.,12.))
        ax.legend(loc='upper right',fontsize=9.1)
    t=read('microwave_orientation_checks')
    points={}
    for tag,_,_ in TAGS:
        points[tag]=[]
        for key,case in [('miss','origin'),('hit','origin'),('interaction','origin'),
                         ('miss','A'),('miss','clear'),('miss','rotated')]:
            v=lookup(t,tag=tag,group=key,case=case,axis='both',map='tsznull')
            points[tag].append((v.value,v.se))
    paired(c,['Miss','Hit','Difference','Subtract A','Away from cuts','Perpendicular'],points,
        'c   Favored minus other at the origin','Difference   [μK / arcmin]',(0.,))
    t=read('microwave_orientation_attribution')
    for tag,_,_ in TAGS:
        points[tag]=[]
        for stage in ['counts_by_region','counts_by_sign','pooled_B','reference_interaction','total']:
            v=lookup(t,tag=tag,stage=stage,term='root')
            points[tag].append((v.change,v.se))
    paired(d,['Geography','Sign counts','Support','Reference','Total'],points,
           'd   From local to pooled with A','Change of zero   [arcsec]',(0.,))
    d.legend(fontsize=9.2,loc='upper left')
    save(fig,'microwave_orientation')


def geography():
    fig,axes=plt.subplots(3,2,figsize=(11.5,8.65),height_ratios=[.84,1.15,1.15])
    fig.subplots_adjust(left=.102,right=.966,top=.94,bottom=.092,wspace=.38,hspace=.58)
    t=read('microwave_geography_strips')
    t=t[t.group=='miss']
    u=read('microwave_geography_prediction')
    u=u[(u['map']=='tsznull')&(u.group=='miss')]
    for i,(key,marks,label) in enumerate([('x',[10.],'RA'),('y',[-5.],'Dec')]):
        a,b,c=axes[:,i]
        r=t[t.axis==key].sort_values('coordinate')
        for ax in (a,b):
            ax.axhline(0.,lw=.8,c=GREY)
            for x in marks:
                ax.axvline(x,ls='--',lw=1.,color=INK)
            if not i:
                ax.set(xlim=(-181.,181.),xticks=np.arange(-180,181,60))
            else:
                ax.set(xlim=(-64.,24.),xticks=np.arange(-60,21,20))
        a.set_title(['a   Which column class is more common?','b   Which row class is more common?'][i],
                    loc='left',pad=9)
        a.bar(r.coordinate,r.imbalance,width=[9.,1.8][i],
              color=np.where(r.imbalance>0.,TEAL,RUST))
        a.set_ylabel('Fraction 0 − fraction 2')
        b.set_title(['c   West slope','d   North slope'][i],loc='left',pad=8)
        b.errorbar(r.coordinate,r.value,yerr=r.se,c=BLUE,fmt='o',ms=3.4,elinewidth=1.1,capsize=1.6)
        b.set(xlabel=label+'   [deg]',ylabel='T slope   [μK / arcmin]')
        rows=[]
        for name,title,color in [('smooth','Smooth',GREY),('fixed','Fixed',TEAL),
                     ('learned','Fitted',RUST),('smooth_fixed','Combined',BLUE)]:
            v=lookup(u,axis=key,model=name)
            rows.append((title,v.gain,v.se,color))
        forest(c,rows,['e   Held-out west predictions','f   Held-out north predictions'][i],
               'Mean squared error reduction   [(μK / arcmin)²]',1.)
        c.set_xlim(-.9,17.8)
    save(fig,'microwave_geography')


def corner():
    fig,(a,b,c,d)=canvas()
    a.axhline(0.,color=GREY,lw=.8)
    a.axvline(0.,color=GREY,lw=.8)
    for dx in [-1.,1.]:
        for dy in [-1.,1.]:
            label='('+('0' if dx>0 else '2')+', '+('0' if dy>0 else '2')+')'
            a.annotate('',(0.,0.),(15*dx,15*dy),
                arrowprops=dict(arrowstyle='->',color=BLUE,lw=1.5,shrinkA=6.,shrinkB=6.))
            a.plot(15*dx,15*dy,'o',color=TEAL,ms=6.)
            a.text(21.3*dx,15*dy,label,ha='center',va='center',fontsize=9.7,color=INK)
    a.plot(0.,0.,'s',color=RUST,ms=6.)
    a.set(xlim=(-27.,27.),ylim=(-20.,20.),xticks=[-15.,0.,15.],yticks=[-15.,0.,15.],
          xlabel='West coordinate   [arcsec]',ylabel='North coordinate   [arcsec]')
    a.set_title('a   Four locations share a grid corner',loc='left',pad=10)
    t=read('microwave_corner_extended')
    t=t[(t['map']=='tsznull')&(t.axis=='mean')&(t.status=='miss')]
    b.axhline(0.,lw=.9,color=GREY)
    for u in [-15.,0.]:
        b.axvline(u,color=GREY,ls='--',lw=.8)
    for tag,col,_ in TAGS:
        v=t[t.tag==tag].sort_values('trial')
        curves(b,v.trial,v.value,v.se,col,tag.upper())
    b.set(xlabel='Coordinate shift   [arcsec]',ylabel='Oriented T slope   [μK / arcmin]',
          xlim=(-36.,15.),xticks=[-30,-15,0,15])
    b.set_title('b   Using actual counts without a match',loc='left',pad=10)
    b.legend(fontsize=9.2,loc='upper right')
    t=read('microwave_corner_checks')
    t=t[(t['map']=='tsznull')&(t.measure=='mid')&(t.assignment=='half')]
    points={}
    for tag,_,_ in TAGS:
        points[tag]=[]
        for status,axis in [('miss','west'),('miss','north'),('miss','mean'),('hit','mean'),('all','mean')]:
            v=lookup(t,tag=tag,status=status,axis=axis)
            points[tag].append((v.value,v.se))
    paired(c,['Miss   west','Miss   north','Miss   mean','Hit   mean','All   mean'],points,
           'c   At the corner','Oriented T slope   [μK / arcmin]',(0.,))
    t=read('microwave_corner_simulation')
    rows=[]
    for key,name in [('independent','Unrelated'),('allocation','Threshold'),('loss','Loss'),
                     ('model','Residual'),('cancellation','Cancellation')]:
        v=lookup(t,scenario=key,term='corner')
        rows.append((name,v['mean'],v.sd,BLUE if key in ['independent','allocation'] else RUST))
    forest(d,rows,'d   Synthetic corner residuals','Mean oriented slope   [model units]',1.)
    save(fig,'microwave_corner')


if __name__=='__main__':
    direction()
    geography()
    corner()
