"""Z50. Core structure, valid-pixel exterior, and radio interactions."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup
from .registration_diagnostics import forest


def profile(ax,t,region,title):
    g=t[(t.test=='AB')&(t.region==region)&(t['map']=='y4')]
    ax.axhline(0.,color=GREY,lw=1.,zorder=-1)
    for key,label,c,mark,delta in [('left','A',TEAL,'o',-.026),('right','B',RUST,'s',.026)]:
        ax.errorbar(g.low_arcmin+.25+delta,g[key],yerr=1.96*g[key+'_se'],
              fmt=mark+'-',color=c,lw=1.15,ms=4.7,capsize=2,label=label)
    if region=='core':
        ax.axvspan(0.,1.,color=BLUE,alpha=.06)
        ax.axvspan(2.,3.,color=BLUE,alpha=.06)
        ax.set(xlim=(0.,3.))
    else:
        ax.axvspan(4.,5.,color=BLUE,alpha=.06)
        ax.axvspan(7.,8.,color=BLUE,alpha=.06)
        ax.set(xlim=(4.,8.))
    ax.set_title(title,loc='left',pad=10)
    ax.set(xlabel='Radius   [arcmin]',ylabel='Mean Compton-y   [10⁻⁶]')
    ax.legend(fontsize=9.5,ncol=2,loc='lower left' if region=='edge' else 'lower right')


def contrast():
    fig,axes=plt.subplots(2,2,figsize=(11.2,7.8))
    fig.subplots_adjust(left=.14,right=.973,hspace=.52,wspace=.52,top=.93,bottom=.088)
    a,b,c,d=axes.ravel()
    t=read('microwave_profiles')
    u=read('microwave_estimates')
    v=read('microwave_selection')
    profile(a,t,'core','a   Source subtraction region')
    profile(b,t,'edge','b   Unmasked exterior')
    rows=[]
    for key,name,col in [('radial','Parallel',TEAL),('radial_x','West',TEAL),
              ('radial_y','North',TEAL),('transverse','Perpendicular',RUST),
              ('control2','Displaced',GREY),('paired2','Paired',BLUE),('all15','Cluster veto',BLUE)]:
        case=key if key in ['control2','paired2','all15'] else 'main'
        test='radial' if case!='main' else key
        row=lookup(v if key=='all15' else u,case=case,test=test,map='tsznull')
        rows.append((name,row.value,row.se,col))
    forest(c,rows,'c   Temperature dipole','Class 0 minus class 2   [μK]',1.)
    rows=[]
    for key,case,name,col in [('y4','main','Standard',TEAL),('cib4','main','CIB deproj.',BLUE),
                 ('triple','main','Triple',RUST),('y4','control2','Displaced',GREY),
                 ('y4','paired2','Paired',TEAL),('y4','all15','Cluster veto',TEAL),
                 ('y4','all15_paired','Veto + paired',TEAL)]:
        row=lookup(v if 'all15' in case else u,case=case,test='edge_mean',map=key)
        rows.append((name,row.value,row.se,col))
    forest(d,rows,'d   Exterior gradient','4–5′ minus 7–8′   [10⁻⁶]',1.)
    save(fig,'microwave_contrast')


def radio():
    fig,axes=plt.subplots(2,2,figsize=(11.6,7.8))
    fig.subplots_adjust(left=.156,right=.975,hspace=.52,wspace=.59,top=.93,bottom=.087)
    a,b,c,d=axes.ravel()
    t=read('microwave_interaction_test')
    u=read('microwave_interaction')
    for j,(ax,test,mapname,title,xlabel) in enumerate([
            (a,'core_AB','y4','a   Compton-y core','Class A minus B   [10⁻⁶]'),
            (b,'radial','tsznull','b   Temperature dipole','Parallel difference   [μK]')]):
        rows=[]
        for key,c1 in [('nvss',TEAL),('sumss',RUST)]:
            r=lookup(t,tag=key,test=test,method='raw')
            label=key.upper()+'  '
            rows.extend([(label+'hit',r.hit,r.hit_se,c1),(label+'miss',r.miss,r.miss_se,c1),
                         (label+'Δ',r.value,r.se,INK)])
        forest(ax,rows,title,xlabel,1.)
        ax.axhline(2.5,color=GREY,alpha=.3,lw=.7)
        rows=[]
        for method,case,name in [('pair','main','Binary'),('correct','main','Corrected'),
                                ('correct','far','Cluster veto'),('off','main','Offset labels')]:
            for tag,c1 in [('nvss',TEAL),('sumss',RUST)]:
                r=lookup(u,tag=tag,method=method,case=case,test=test,map=mapname)
                rows.append((name+'  '+('N' if tag=='nvss' else 'S'),r.value,r.se,c1))
        ax=[c,d][j]
        forest(ax,rows,['c   Change in core contrast','d   Change in parallel contrast'][j],
               ['Miss minus hit   [10⁻⁶]','Miss minus hit   [μK]'][j],1.)
        ax.axhline(1.5,lw=.7,color=GREY,alpha=.3)
    save(fig,'microwave_radio')


def protection():
    fig,axes=plt.subplots(2,2,figsize=(11.4,7.9))
    fig.subplots_adjust(left=.099,right=.97,hspace=.55,wspace=.34,top=.88,bottom=.09)
    p=read('microwave_relabel')
    v=read('microwave_envelope')
    j=read('microwave_joint')
    g=read('microwave_greedy')
    for i,tag in enumerate(['nvss','sumss']):
        top,low=axes[:,i]
        q=j[j.tag==tag]
        start=q.iloc[0]
        for ax in [top,low]:
            ax.axhline(0.,lw=.95,color=INK,ls='-')
            ax.axvline(start.inferred,ymin=.14 if ax is top else 0.,lw=1.2,color=GREY,ls=':')
            ax.axvline(start.background,ymin=.14 if ax is top else 0.,lw=1.2,color=GREY,ls='--')
            ax.set_xlabel('Matches relabeled as empty')
        for key,label,col in [('core_AB','Core',TEAL),('radial_x','West',RUST),('radial_y','North',BLUE)]:
            h=v[(v.tag==tag)&(v.test==key)]
            u=lookup(p,tag=tag,case='main',direction='remove',test=key)
            line=h[h.k<=u.flips]
            top.plot(line.k,line.fraction,label=label,lw=2.,color=col)
            top.plot([u.flips],[0.],'o',ms=5.5,c=col)
            top.text(u.flips,-.08,str(int(u.flips)),ha='center',va='center',color=col,fontsize=9)
        top.set_title('ab'[i]+'   '+tag.upper()+'   ·   Separate contrasts',loc='left',pad=10)
        top.set(ylim=(-.16,1.05),xlim=(-2.,1.06*max(
            p.loc[(p.tag==tag)&(p.case=='main')&(p.direction=='remove'),'flips'])),
            ylabel='Signed numerator / initial value')
        path=g[g.tag==tag]
        low.plot(path.changed,path.value,color=INK,lw=1.9,label='One common path')
        axis=q.sort_values('budget').drop_duplicates('budget')
        low.plot(axis.budget,axis.lower,'o',color=RUST,ms=5.5,label='Lower bound')
        for _,row in axis.iterrows():
            low.plot([row.budget]*2,[row.lower,row.upper],color=GREY,alpha=.55,lw=.9,zorder=0)
        low.set_title('cd'[i]+'   '+tag.upper()+'   ·   Shared labels',loc='left',pad=10)
        low.set(ylabel='Mean dipole interaction   [μK]')
    h1,n1=axes[0,0].get_legend_handles_labels()
    h2,n2=axes[1,0].get_legend_handles_labels()
    fig.legend(h1+h2,n1+n2,ncol=5,loc='upper center',bbox_to_anchor=(.52,.99),
               columnspacing=2.,handlelength=2.)
    save(fig,'microwave_bounds')


if __name__=='__main__':
    contrast()
    radio()
    protection()
