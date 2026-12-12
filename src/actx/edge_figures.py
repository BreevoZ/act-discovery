"""Membership-edge results from the scenario and measurement tables."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from .figures import INK,BLUE,TEAL,AMBER,GREY,RUST,RESULTS,save


def table(name):
    return pd.read_csv(RESULTS/(name+'.csv'))


def bars(ax,df,tag,name,color,labels,point='ratio',lower='ratio_lo',upper='ratio_hi'):
    d=df.set_index(tag).loc[name]
    for j,row in enumerate(d.itertuples()):
        r=getattr(row,point)
        lo=getattr(row,lower)
        hi=getattr(row,upper)
        ax.errorbar(r,j,xerr=[[r-lo],[hi-r]],fmt='o',color=color[j],capsize=2.6,ms=5,lw=1.5)
    ax.set(yticks=range(len(name)),yticklabels=labels,ylim=(len(name)-.38,-.65))
    ax.tick_params(axis='y',length=0)
    ax.grid(axis='x',alpha=.14)


def profile():
    d=table('pivotal_radial')
    scan=table('pivotal_scan')
    f=table('pivotal_stats')
    fig=plt.figure(figsize=(10.8,7.1))
    gs=fig.add_gridspec(2,2,hspace=.46,wspace=.35)
    for j,(key,title,color,lim) in enumerate([
            ('primary','Broad redshift slice',BLUE,(.07,.80)),
            ('separated','Separated in redshift',TEAL,(.05,.40))]):
        ax=fig.add_subplot(gs[0,j])
        ax.set_title('ab'[j]+'   '+title,loc='left',pad=9)
        ax.axvline(1,color=GREY,lw=.95,ls='--')
        for survey,c,label in [('random',GREY,'Scaled randoms'),('data',color,'DESI LRGs')]:
            s=d[(d.window==key)&(d.survey==survey)]
            ax.fill_between(s.x,s.rate-s.se,s.rate+s.se,color=c,alpha=.15,lw=0)
            ax.plot(s.x,s.rate,color=c,lw=1.2,label=label)
        row=f[(f.window==key)&(f.threshold==6)].iloc[0]
        ax.scatter([.99,1.01],[row.inside,row.outside],color=INK,marker='D',s=27,
                   edgecolor='white',lw=.8,zorder=5,label='Intercepts')
        ax.set(xlabel=r'Projected separation   $x=R/r_{500}$',ylabel=r'LRGs per center per unit $x$',
               xlim=(.5,1.5),ylim=lim)
        ax.set_xticks(np.arange(.5,1.51,.1),minor=True)
        ax.text(.025,.92,f'{row.n:,} centers',transform=ax.transAxes,color=INK,fontsize=9,weight='bold')
        if j==0:
            handles,names=ax.get_legend_handles_labels()
            ax.legend([handles[k] for k in [1,0,2]],[names[k] for k in [1,0,2]],
                      fontsize=8,loc='lower right',ncol=3,handlelength=1.3,columnspacing=.9,
                      frameon=True,edgecolor='none',facecolor='white',framealpha=.90)
    for j,(key,title,color,lim) in enumerate([
            ('primary','Broad slice',BLUE,(-.12,.28)),('separated','Separated slice',TEAL,(-.08,.14))]):
        ax=fig.add_subplot(gs[1,j])
        ax.set_title('cd'[j]+'   '+title+' across trial radii',loc='left',pad=9)
        for name,c,lab in [(key+'_data',color,'DESI LRGs'),(key+'_random',GREY,'Scaled randoms')]:
            s=scan[(scan.field==name)&(scan.h==.2)]
            ax.fill_between(s.x,s.simultaneous_lo,s.simultaneous_hi,color=c,alpha=.13,lw=0)
            ax.plot(s.x,s.estimate,c=c,lw=1.6,label=lab)
        ax.axhline(0,c=INK,lw=.8)
        ax.axvline(1,c=GREY,lw=.95,ls='--')
        q=f[(f.window==key)&(f.threshold==6)].iloc[0]
        ax.text(1.03,q.estimate,f'{q.estimate:+.3f} ± {q.se:.3f}',color=color,fontsize=10,weight='bold')
        ax.set(xlim=(.60,1.40),ylim=lim,xlabel=r'Trial edge   [$r_{500}$]',ylabel='Inside − outside intensity')
        ax.grid(axis='y',alpha=.13)
    save(fig,'membership_edge')


def spectroscopy():
    fig=plt.figure(figsize=(10.9,6.8))
    gs=fig.add_gridspec(2,2,hspace=.53,wspace=.55,width_ratios=[1.2,1])
    d=table('pivotal_spectra')
    f=d[(d['sample']=='base')&(d.sign=='both')]
    for j,(title,lim,ylim) in enumerate([('Small redshift offsets',(0.,.010),(0.,62.)),
                                          ('Larger offsets',(.01,.15),(-1.3,4.8))]):
        ax=fig.add_subplot(gs[j,0])
        ax.set_title('ab'[j]+'   '+title,loc='left',pad=8)
        ax.axhline(0.,lw=.7,color=INK)
        m=f[(f.lo_u>=lim[0])&(f.hi_u<=lim[1])]
        x=(m.lo_u+m.hi_u)/2
        w=m.hi_u-m.lo_u
        co=BLUE if j==0 else TEAL
        if j:
            ax.axvspan(.01,.05,color=TEAL,lw=0,alpha=.075)
            ax.axvline(.05,color=TEAL,ls='--',lw=.8)
            ax.text(.052,4.05,'Upper cut',color=TEAL,fontsize=8.5)
        ax.errorbar(x,m.rate,yerr=m.rate_se,xerr=w/2,fmt='o',c=co,ms=4.5,lw=1.4,
                    capsize=0)
        ax.set(xlim=lim,ylim=ylim,ylabel=r'Jump per unit $u$',
               xlabel=r'$u=|z_\mathrm{LRG}-z_c|/(1+z_c)$')
        ax.grid(axis='y',alpha=.14)
    d=table('pivotal_separations')
    ax=fig.add_subplot(gs[:,1])
    ax.set_title('c   Separated share of the jump',loc='left',pad=8)
    keys=['base','known','lrg_only','exact_z','secure','small_z','large_z','m1','m_low','N10','i',
          'no_i','narrow','unit','deeper','net']
    names=['All references','WH24 spectra','Other matches','DESI central z','Tight agreement',
           r'$z\leq 0.7$',r'$z>0.7$',r'$M\geq 1$',r'$M< 1$',r'$N\geq 10$',
           'With i band','Without i band','Half-width 0.1','Unit weights','At least 3 tiles','Minus randoms']
    df=d[d.lim==.01]
    mean=df.loc[df['sample']=='base','ratio'].item()
    ax.axvline(mean,ls='--',lw=1.,c=TEAL)
    for y in [4.5,11.5]:
        ax.axhline(y,color=GREY,lw=.5,alpha=.5)
    bars(ax,df,'sample',keys,[INK]+[BLUE]*4+[TEAL]*7+[RUST]*4,names)
    ax.set(xlim=(.045,.64),xlabel=r'$J(0.01\leq u<0.05)\,/\,J(u<0.05)$')
    save(fig,'membership_redshift')


def bounds():
    fig=plt.figure(figsize=(10.5,6.8))
    gs=fig.add_gridspec(2,2,hspace=.48,wspace=.33)
    d=table('bound_curves')
    f=table('transport_max')
    for j,(key,color,txt) in enumerate([('primary',BLUE,'Broad slice'),('separated',TEAL,'Separated slice')]):
        ax=fig.add_subplot(gs[0,j])
        ax.set_title('ab'[j]+'   '+txt,loc='left',pad=9)
        r=d[(d.window==key)&(d.threshold<=18)]
        for name,err,c,m,label in [('jump','jump_se',color,'o',r'Jump at $N\geq n$'),('exact_in','exact_se',GREY,'s',r'Inside at $N=n$')]:
            ax.errorbar(r.threshold,r[name],r[err],c=c,marker=m,ms=4,capsize=2,lw=1.45,label=label)
        ax.legend(loc='upper left',fontsize=9)
        ax.set(xlabel=r'Count threshold  $n$',ylabel='Intensity per selected center',
               xlim=(5.6,18.4),xticks=np.arange(6,19,2),ylim=(0.,.85 if j==0 else .42))
        ax.grid(axis='y',alpha=.14)
        ax=fig.add_subplot(gs[1,j])
        ax.set_title('cd'[j]+'   Allowing a richness increment',loc='left',pad=9)
        u=f[(f.window==key)&(f.model=='gain')&(f.m==1)]
        ax.plot(u.amount,u.t,c=color,marker='o',ms=4,lw=1.5)
        ax.axhline(u.critical.iloc[0],color=RUST,lw=1.2,ls='--')
        ax.axhline(0.,color=INK,lw=.8)
        ax.text(14.9,3.64,'Joint 95% threshold',color=RUST,ha='right',fontsize=8.5)
        ax.set(xlabel=r'Maximum allowed change in richness  $d$',ylabel=r'Largest violation  [standard errors]',
               xlim=(-.32,15.32),xticks=np.arange(0,16,3),ylim=(0.,15.0 if j==0 else 9.))
        ax.grid(axis='y',alpha=.14)
    save(fig,'membership_bounds')


def act():
    fig=plt.figure(figsize=(10.6,4.5))
    gs=fig.add_gridspec(1,2,wspace=.18)
    d=table('edge_checks')
    for j,(field,color,title,xlab,lim) in enumerate([
            ('y',RUST,'Compensated pressure',r'Difference  [$10^{-6}$ Compton $y$]',(-.75,1.89)),
            ('k',TEAL,'CMB lensing',r'Difference in filtered convergence  $\kappa$',(-.142,.096))]):
        ax=fig.add_subplot(gs[0,j])
        ax.set_title('ab'[j]+'   '+title,loc='left',pad=9)
        f=d[(d.window=='primary')&(d.field==field)].copy()
        f['key']=f.variant+f.threshold.astype(str)
        labels=[r'Primary   $N\geq 6$',r'Primary   $N\geq 10$','Both maps','Source cuts','Unit weights',
                'At least 3 tiles','Minus randoms','Half-width 0.1','Quadratic']
        k=['default6','default10','common6','source6','raw6','deep6','net6','h0.106','quadratic6']
        ax.axvline(0.,color=INK,lw=.85)
        ax.axhline(1.5,color=GREY,lw=.55)
        ax.axhspan(-.65,1.5,color=color,alpha=.06,lw=0)
        bars(ax,f,'key',k,[color]*2+[GREY]*7,labels if not j else ['']*len(k),'change','change_lo','change_hi')
        ax.set(xlim=lim,xlabel=xlab)
    save(fig,'membership_act')


if __name__=='__main__':
    profile()
    spectroscopy()
    bounds()
    act()
