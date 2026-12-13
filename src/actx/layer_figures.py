"""Z29. Conditional reference check and outer-scale optical allocation."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,RUST,INK,GREY,lookup,legend
from .shell_figures import rows
from .square_figures import interval,SURVEY,TAGS

NAMES=SURVEY[:2]
TAGS=TAGS[:2]
PARTS=[('Coarse P',BLUE,'o'),('Within layers W',RUST,'s'),('Total',INK,'D')]


def optical():
    t=read('radius_layer_optical')
    f,axes=plt.subplots(1,2,figsize=(10.6,4.2))
    f.subplots_adjust(top=.78,left=.095,bottom=.16,right=.98,wspace=.32)
    legend(f,NAMES)
    for j,(ax,title) in enumerate(zip(axes,['a   Coarse and internal variation','b   Test of the conditional reference'])):
        ax.set_title(title,loc='left',pad=10)
        ax.set_xticks(range(3),[8,12,16])
        ax.set_xlabel(r'Outer radius   [$h^{-1}$ Mpc]',labelpad=6)
        ax.set_xlim(-.48,2.48)
        ax.grid(axis='y',alpha=.1)
    for j,(tag,(_,col,marker)) in enumerate(zip(TAGS,NAMES)):
        v=t[(t.survey==tag)&(t.model=='raw')]
        for i,rad in enumerate([8,12,16]):
            p,w,d=[lookup(v,radius=rad,quantity=q) for q in ['p2','w2','gap']]
            x=i-.125+.25*j
            axes[0].bar(x,p.value,color=col,width=.215,alpha=.95)
            axes[0].bar(x,w.value,color=col,bottom=p.value,width=.215,alpha=.30)
            axes[1].errorbar(x,d.value,yerr=d.se*1.96,c=col,fmt=marker,ms=6,capsize=3)
    axes[0].set_ylim(0.,1.91)
    axes[0].set_ylabel('Raw second moment',labelpad=6)
    axes[0].text(.03,.93,'Solid  P²     Pale  W²',transform=axes[0].transAxes,color=GREY)
    axes[1].set_yscale('log')
    axes[1].set_ylabel('Observed W² minus predicted W²',labelpad=5)
    save(f,'layer_optical')


def contributions():
    t=read('radius_layer_contrasts')
    t=t[(t.width==6)&t.contrast.eq('pair12_16')&t.field.eq('y4')]
    f,axes=plt.subplots(2,2,figsize=(11.,7.05))
    f.subplots_adjust(left=.17,right=.98,top=.855,bottom=.09,hspace=.46,wspace=.16)
    legend(f,PARTS)
    labels=['Joint','Omit V and J','All radii controlled','Change from joint']
    ys=[3.75,2.65,1.55,.1]
    for i,tag in enumerate(TAGS):
        for j,(key,title) in enumerate([('edge','Local edge'),('broad','Broad contrast')]):
            ax=axes[i,j]
            z=t[t.survey.eq(tag)&t['filter'].eq(key)]
            for y,model in zip(ys,['joint','marginal','shared','shared_change']):
                for h,(part,(_,col,marker)) in enumerate(zip(['P','W','full'],PARTS)):
                    val=lookup(z,model=model,part=part)
                    interval(ax,y+.24*(1-h),val,col,marker)
            rows(ax,ys,labels if j==0 else ['']*4,r'Contribution   [$10^{-9}$ in ordinary y]',
                 NAMES[i][0]+'     '+title)
            ax.axhline(.8,c=GREY,alpha=.4,lw=.75)
    save(f,'layer_attribution')


def shares():
    t=read('radius_layer_shares')
    t=t[t.width.eq(6)]
    f,axes=plt.subplots(1,2,figsize=(10.8,4.45))
    f.subplots_adjust(left=.201,right=.98,top=.77,bottom=.17,wspace=.15)
    legend(f,NAMES)
    ys=[3.,2.,1.,0.]
    for j,(ax,key,title) in enumerate(zip(axes,['edge','broad'],['a   Local edge','b   Broad contrast'])):
        for h,field in enumerate(['spectra','matched','y4','cib4']):
            for i,(tag,(_,col,m)) in enumerate(zip(TAGS,NAMES)):
                val=lookup(t,survey=tag,filter=key,field=field)
                if val.set95!='bounded':
                    raise ArithmeticError('unbounded interval')
                xerr=100.*np.array([[val.ratio-val.left],[val.right-val.ratio]])
                ax.errorbar(100.*val.ratio,ys[h]+.14-.28*i,xerr=xerr,c=col,fmt=m,
                             ms=5,capsize=3,lw=1.2,mec='white',mew=.6,zorder=4)
        ax.set_yticks(ys,['Spectra','Matched ACT pairs','Ordinary y','CIB deprojected y'] if j==0 else ['']*4)
        ax.set_ylim(-.5,3.5)
        ax.tick_params(axis='y',length=0,pad=7)
        ax.spines['left'].set_visible(False)
        ax.axvline(100.,lw=.8,c=GREY,ls='--')
        ax.grid(axis='x',alpha=.12)
        ax.set_title(title,loc='left',pad=10)
        ax.set_xlabel('Signed coarse share   [%]',labelpad=6)
    save(f,'layer_shares')


if __name__=='__main__':
    optical()
    contributions()
    shares()
