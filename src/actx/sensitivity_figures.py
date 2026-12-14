"""Z37. Selection sensitivity, coverage tests, and behavior near training singularities."""
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import t as student
from .completeness_figures import read,save,lookup,BLUE,TEAL,RUST,GREY,INK,legend
from .rank_figures import cross

MAIN=[('base','60′ counts',BLUE,'o'),('short','3.7′ counts',RUST,'s'),
      ('joint','Counts and weights',TEAL,'D')]
CASES=[('main','Main'),('strict','Strict coverage'),('mask5','Mask clusters'),
       ('low','Lower redshift'),('high','Higher redshift'),('deep','Three or more tiles')]


def paths():
    tab=read('sensitivity_track')
    fig,(a,b)=plt.subplots(1,2,figsize=(11.66,4.8))
    fig.subplots_adjust(top=.875,bottom=.17,left=.08,right=.98,wspace=.32)
    t=tab[tab['case'].eq('main')&tab.field.eq('y4')]
    a.set_title('a   Two large changes nearly cancel',loc='left',pad=10)
    v=t[t.model.eq('base')].sort_values('t')
    for name,label,color,marker in [('refit','Training',BLUE,'o'),('projection','Projection',RUST,'s'),
                                    ('change','Combined',INK,'D')]:
        x=100.*v.t.values
        y=v[name].values*1.e3
        err=v[name+'_se'].values*student.ppf(.975,215)*1.e3
        a.fill_between(x,y-err,y+err,color=color,lw=0,alpha=.15)
        a.plot(x,y,color=color,label=label,marker=marker,lw=1.8,ms=4.9,mec='white',mew=.6)
    a.legend(loc='upper left')
    a.set(xlim=(-1.,51.),xlabel='Assumed missing fraction   [%]',
          ylabel=r'Change in prediction   [$10^{-9}$ in y]')
    cross(a,False)
    b.set_title('b   Remaining gap on the same sky',loc='left',pad=10)
    u=read('sensitivity_simultaneous')
    for field,label,color,marker in [('y4','Ordinary y',BLUE,'o'),('cib4','One CIB constraint',TEAL,'s')]:
        v=u[(u.width==6)&u.field.eq(field)].sort_values('t')
        x=v.t.values*100.
        center=v.value.values*1.e3
        b.fill_between(x,v.lower.values*1.e3,v.upper.values*1.e3,lw=0,color=color,alpha=.125)
        if field=='y4':
            b.plot(x,1.e3*v.bonf_low.values,c=GREY,lw=1.5,ls='--',label='Bonferroni lower limit, ordinary y')
        b.plot(x,center,c=color,marker=marker,ms=5.7,mec='white',mew=.7,lw=1.2,
               markevery=(0 if field=='y4' else 1,2),zorder=4,label=label)
    b.set(xlim=(-1.,51.),xlabel='Assumed missing fraction   [%]',ylim=(-.8,20.),
          ylabel=r'Measured minus predicted   [$10^{-9}$ in y]')
    b.legend(loc='center left',bbox_to_anchor=(.006,.43),handlelength=1.6)
    cross(b,False)
    save(fig,'sensitivity_response')


def cases():
    tab=read('sensitivity_track')
    t=tab[tab.t.eq(.5)&tab.field.eq('y4')]
    fig,(a,b)=plt.subplots(1,2,figsize=(11.65,5.34))
    fig.subplots_adjust(top=.817,bottom=.154,left=.166,right=.985,wspace=.12)
    y=np.arange(len(CASES))[::-1]
    styles=[r[1:] for r in MAIN]
    legend(fig,styles,1.)
    for i,(name,desc,color,marker) in enumerate(MAIN):
        for x,(case,title) in zip(y,CASES):
            q=lookup(t,model=name,case=case)
            for ax,key in zip([a,b],['change','gap']):
                val=q[key]*1.e3
                err=q[key+'_se']*1.e3*student.ppf(.975,215)
                ax.errorbar(val,x+.21*(1-i),xerr=err,fmt=marker,color=color,ms=5.6,
                            elinewidth=1.37,capsize=2.,mec='white',mew=.57)
    for j,ax in enumerate([a,b]):
        ax.set_yticks(y,[label for _,label in CASES] if j==0 else [])
        ax.set_ylim(-.56,5.56)
        ax.tick_params(axis='y',length=0,pad=6)
        ax.spines['left'].set_visible(False)
        for pos in y[1::2]:
            ax.axhspan(pos-.47,pos+.47,lw=0,color=GREY,alpha=.064)
        cross(ax)
    a.set_title('a   Change from assuming half lost',loc='left',pad=11)
    b.set_title('b   Gap after that correction',loc='left',pad=11)
    a.set_xlabel(r'Change in prediction   [$10^{-9}$ in y]',labelpad=7)
    b.set_xlabel(r'Measured minus predicted   [$10^{-9}$ in y]',labelpad=7)
    save(fig,'sensitivity_coverage')


def limit():
    path=read('sensitivity_path')
    extra=read('sensitivity_extreme')
    tags=[('base','Counts',BLUE,'o'),('weight','Weights',RUST,'s'),
          ('joint','Counts and weights',TEAL,'D')]
    fig,axes=plt.subplots(1,2,figsize=(11.82,4.84))
    fig.subplots_adjust(top=.8,bottom=.175,left=.079,right=.984,wspace=.17)
    legend(fig,[x[1:] for x in tags]+[('Observed',INK,'_')],.998)
    for ax,field,title in zip(axes,['y4','cib4'],['a   Ordinary y','b   One CIB constraint']):
        ax.set_title(title,loc='left',pad=10)
        v=path[path.field==field]
        goal=v.goal.values[0]*1.e3
        ax.axhline(goal,color=INK,lw=1.4,ls='--',zorder=1)
        ax.axvspan(100.,2.e6,alpha=.085,color=RUST,lw=0,zorder=-4)
        ax.axvline(100.,alpha=.55,color=RUST,lw=.8,zorder=-4)
        for key,label,color,marker in tags:
            q=v[v.model==key].sort_values('amplification')
            z=extra[extra.model.eq(key)&extra.field.eq(field)]
            ax.plot(q.amplification,1.e3*q.pred,c=color,lw=1.85)
            row=lookup(z,tag='maximum')
            ax.plot(1./row.floor,1.e3*row.pred,marker,color=color,mec='white',mew=.7,ms=6.8)
            for x in z[z.tag=='cross'].floor:
                ax.plot(1./x,goal,marker,color=color,ms=7,mec=color,mfc='white',mew=1.4,zorder=4)
        ax.set(xscale='log',xlim=(.79,2.e6),ylim=(-6.6,55.5),
               xlabel='Largest inverse amplification')
        ax.text(.375,.96,'Amplification above 100×',transform=ax.transAxes,
                ha='left',va='top',color=RUST,fontsize=9.)
        ax.grid(axis='y',alpha=.10)
        ax.axhline(0.,color=GREY,lw=.8,alpha=.62)
    axes[0].set_ylabel(r'Prediction   [$10^{-9}$ in y]')
    save(fig,'sensitivity_limit')


if __name__=='__main__':
    paths()
    cases()
    limit()
