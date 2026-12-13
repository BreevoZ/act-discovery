"""Conditional density paths and repeated-spectrum effects."""
import matplotlib.pyplot as plt
import numpy as np
from .completeness_figures import read,lookup,styling,legend,whisker,save,BLUE,RUST,GREY,TEAL,INK
from .rank_figures import cross
from .thin_stats import PATH


def main():
    d=read('thinning_path').query("field=='mv_low' and basis=='full' and width==6")
    s=read('thinning_draws').query("field=='mv_low' and basis=='full'")
    fig,(a,b)=plt.subplots(1,2,figsize=(10.8,4.65),gridspec_kw=dict(width_ratios=[1.23,1.]))
    fig.subplots_adjust(left=.085,right=.982,top=.855,bottom=.245,wspace=.46)
    cross(a,False)
    for j,(tag,color,label,m) in enumerate([('elg_high',RUST,'ELG','o'),('lrg_high',BLUE,'LRG','s')]):
        sub=d[(d.tag==tag)&(d.footprint=='act')]
        t=sub.set_index('quantity').loc[list(PATH)].iloc[::-1]
        p=np.array(list(PATH.values()))[::-1]
        a.plot(p,t.value*1.e6,color=color,marker=m,lw=1.45,label=label,ms=5)
        q=s[(s.tag==tag)&(s.footprint=='act')]
        a.scatter(.5+(2*j-1)*np.linspace(.03,.081,len(q)),q['pair']*1.e6,s=9,
                  edgecolors='none',color=color,alpha=.64)
        a.plot([.5],[q['pair'].mean()*1.e6],marker='D',ms=4.,mec=INK,mfc='white',zorder=7)
        a.plot([0.,1.],[0.,t.value.iloc[-1]*1.e6],ls='--',lw=.92,color=color,alpha=.5)
    a.set_title('a   ACT projection with fewer spectra',loc='left',pad=11)
    a.set_ylabel(r'Center-only projection  [$10^{-6}$]')
    a.set_xticks([0,.125,.25,.5,.75,1.],['0','1/8','1/4','1/2','3/4','1'])
    a.set_xlim(-.04,1.045)
    a.set_ylim(-3,72)
    a.set_xlabel('Retention probability',labelpad=6)
    a.legend(loc='upper left',frameon=False)
    ticks=[4.2,3.,1.2,0.]
    styles=[('Including group means',TEAL,'D'),('Ignoring group means',GREY,'o')]
    for y,foot,tag in zip(ticks,['act']*2+['external']*2,['elg_high','lrg_high']*2):
        for delta,kind,(_,color,mark) in zip([.16,-.16],['self','naive'],styles):
            v=lookup(d,footprint=foot,tag=tag,quantity=kind+'_along_mark')
            whisker(b,y+delta,v,color,mark,100.)
    styling(b,ticks,['ACT   ELG','ACT   LRG','Planck   ELG','Planck   LRG'],
            'Same-spectrum term  [%]','b   Variance along the fitted direction')
    b.axhline(2.1,color=GREY,lw=.8,alpha=.3)
    b.set_xlim(65,94)
    legend(fig,styles,top=.095)
    save(fig,'cmass_thinning')


if __name__=='__main__':
    main()
