"""Z19–21. Reciprocal temperature estimates and selection diagnostics."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY,lookup,legend
from .rank_figures import cross

GOLD='#975d0e'
NAMES=['red_high','blue_high','red_low','boss_low']
ROLES=['LRG ← ELG','ELG ← LRG','LRG ← CMASS','CMASS ← LRG']
BRANCH=[('red','LRG targets',BLUE,'o'),('reverse','ELG + CMASS targets',RUST,'s')]


def point(ax,y,row,color,shape,factor=1.,key='value',error='se'):
    df=row.df if 'df' in row else row.regions-1
    dx=student.ppf(.975,df)*row[error]*factor
    ax.errorbar(row[key]*factor,y,xerr=dx,fmt=shape,c=color,capsize=2.1,
                lw=1.35,ms=5,mec='white',mew=.5,zorder=5)


def rows(ax,ys,labels,xlabel,title,xlim=None):
    cross(ax)
    ax.set_yticks(ys,labels)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=7)
    ax.set_ylim(ys[-1]-.61,ys[0]+.61)
    ax.set_title(title,loc='left',pad=12)
    ax.set_xlabel(xlabel,labelpad=7)
    if xlim:
        ax.set_xlim(*xlim)


def profiles():
    t=read('shell_profiles')
    t=t[(t['mask']=='main')&(t.kind=='value')&(t.proxy=='cross_primary')]
    f,axes=plt.subplots(1,2,figsize=(10.8,4.36),sharey=True)
    f.subplots_adjust(top=.77,bottom=.155,left=.08,right=.975,wspace=.10)
    for ax,(key,title) in zip(axes,[('B','a   Blackbody map'),('tsznull','b   Thermal SZ deprojected')]):
        cross(ax,False)
        ax.set_title(title,loc='left',pad=10)
        for (name,label,c,m),delta in zip(BRANCH,[-.07,.07]):
            z=t[(t['sample']==name)&(t.field==key)]
            x=z.radius.values
            ax.plot(x+delta,z.value*1000.,lw=.95,color=c,alpha=.65)
            ax.errorbar(x+delta,z.value*1000.,yerr=1000.*z.se*student.ppf(.975,z.regions-1),
                        fmt=m,c=c,ms=5,capsize=2.2,lw=1.35)
        ax.set_xticks([1.5,2.1,3,4.5,6],['1.5','2.1','3','4.5','6'])
        ax.set_xlabel('Aperture radius  [arcmin]',labelpad=7)
        ax.set_xlim(1.17,6.36)
    axes[0].set_ylabel('Slope  [nK per proxy RMS]',labelpad=5)
    axes[0].set_ylim(-96,96)
    legend(f,[x[1:] for x in BRANCH],.987)
    save(f,'shell_profiles')


def alternatives():
    t=read('shell_sensitivity')
    p=read('shell_balance_sky')
    off=read('shell_offset_profiles')
    methods=['cross_primary','strict','cross_raw','remove_both','remove_old','local','near','far']
    labels=['Z19 primary','Wider clearance','Raw optical weight','Remove both even fields',
            'Remove Z1 proxy','Local sign balance','Center − near sky','Center − far sky']
    ys=[8.4,7.4,6.4,5.4,4.4,3.4,1,0]
    f,axes=plt.subplots(1,2,figsize=(11.3,5.7))
    f.subplots_adjust(top=.824,bottom=.117,left=.20,right=.972,wspace=.14)
    for k,(field,title) in enumerate([('B','a   Blackbody'),('tsznull','b   Thermal SZ deprojected')]):
        ax=axes[k]
        for i,(method,y) in enumerate(zip(methods,ys)):
            for (name,label,c,m),delta in zip(BRANCH,[.176,-.176]):
                col,err='value','se'
                if method in ['near','far']:
                    r=lookup(off,sample=name,field=['B','T'][k],radius=1.5,mask='main',offset=method)
                    col,err='excess','excess_se'
                elif method=='local':
                    r=lookup(p,sample=name,mask='main',field=field,radius=1.5,method=method,width=6)
                else:
                    r=lookup(t,sample=name,field=field,mask='strict' if method=='strict' else 'main',
                             method='cross_primary' if method=='strict' else method,width=6)
                point(ax,y+delta,r,c,m,1000.,col,err)
        ax.axhline(2.2,color=GREY,lw=.7,alpha=.4)
        ax.axhspan(7.95,8.85,color=BLUE,alpha=.05,lw=0)
        rows(ax,ys,labels if not k else ['']*len(ys),'1.5′ response  [nK per proxy RMS]',title,
             [(-27,55),(-52,117)][k])
    legend(f,[x[1:] for x in BRANCH],.992)
    save(f,'shell_controls')


def odd_even():
    t=read('shell_balance_values')
    t=t[(t.width==6)&(t.variant=='coarse')&(t.reference=='cross')]
    f,axes=plt.subplots(1,2,figsize=(10.8,4.76),sharex=True)
    f.subplots_adjust(top=.785,bottom=.167,left=.14,right=.977,wspace=.105)
    ys=[4,3,1,0]
    models=[('Raw product',INK,'D'),('Repeated source',TEAL,'o'),('Distinct sources',RUST,'s')]
    alt=[('Raw product',INK,'D'),('External balance',GOLD,'o'),('Local balance',BLUE,'s')]
    for k,(ax,title,items,style) in enumerate(zip(axes,['a   Decomposition','b   Removing a count imbalance'],
                    [('odd_even','same_index','distinct_index'),('odd_even','external','local')],[models,alt])):
        for i,(term,(label,c,m)) in enumerate(zip(items,style)):
            for y,sample in zip(ys,NAMES):
                r=lookup(t,sample=sample,term=term)
                point(ax,y+.22*(1-i),r,c,m)
            ax.plot([],[],ls='none',marker=m,c=c,label=label,ms=5)
        ax.axhline(2,color=GREY,lw=.7,alpha=.4)
        rows(ax,ys,ROLES if not k else ['']*4,'Product on the original RMS scale',title,(-.097,.163))
        ax.legend(ncol=3,fontsize=8.25,bbox_to_anchor=(.47,1.24),loc='upper center',
                  handletextpad=.27,columnspacing=.78,borderaxespad=.15)
    save(f,'shell_imbalance')


def forecast():
    g=read('shell_forecast_estimates')
    t=g[(g.area=='north')&(g.width==6)]
    f,axes=plt.subplots(1,2,figsize=(10.8,4.42),gridspec_kw={'width_ratios':[1.3,1.]})
    f.subplots_adjust(top=.76,bottom=.163,left=.148,right=.97,wspace=.14)
    ys=[4,3,1,0]
    style=[('Observed',INK,'o'),('Abundance prediction',TEAL,'s'),('Residual',RUST,'D')]
    for i,(y,n) in enumerate(zip(ys,NAMES)):
        for j,key in enumerate(['raw','paired_prediction']):
            r=lookup(t,sample=n,term=key)
            point(axes[0],y+.17-j*.34,r,*style[j][1:])
        r=lookup(t,sample=n,term='paired_residual')
        point(axes[1],y,r,*style[2][1:])
    for ax in axes:
        ax.axhline(2,color=GREY,lw=.7,alpha=.4)
        ax.axhspan(3.55,4.45,color=RUST,lw=0,alpha=.06)
    rows(axes[0],ys,ROLES,'Original odd × even scale','a   Northern transfer  ·  Dec > +25°',(-.115,.195))
    rows(axes[1],ys,['']*4,'Observed − predicted','b   Error including training uncertainty',(-.046,.065))
    legend(f,style,.99)
    save(f,'shell_forecast')


def conditioning():
    t=read('shell_condition_estimates')
    u=t[(t.width==6)&(t.term=='residual')]
    style=[('Actual LRGs',INK,'D'),('Reassigned distances',RUST,'o'),('Actual − reassigned',BLUE,'s')]
    labels=['North   all','North   1–2 tiles','North   ≥3 tiles','North   imaging S','North   imaging N',
            'North   narrow','ACT footprint']
    items=[('north',key,'broad') for key in ['all','tile12','tile34','phot_s','phot_n']]
    items+=[('north','all','narrow'),('act','all','broad')]
    ys=[7,5.6,4.6,3.6,2.6,1.35,0]
    f,(a,b)=plt.subplots(1,2,figsize=(11.,5.7),gridspec_kw={'width_ratios':[1.2,1.]})
    f.subplots_adjust(top=.825,bottom=.12,left=.166,right=.98,wspace=.27)
    for (area,key,scheme),y in zip(items,ys):
        for j,part in enumerate(['actual','background','excess']):
            r=lookup(u,area=area,subset=key,shuffle=scheme,part=part)
            point(a,y+.23*(1-j),r,*style[j][1:])
    rows(a,ys,labels,'Residual from abundance prediction','a   Angle and distance',(-.033,.074))
    a.axhspan(6.53,7.47,color=RUST,lw=0,alpha=.06)
    v=t[(t.area=='north')&(t.subset=='all')&(t.term=='residual')&(t.shuffle=='broad')]
    y=np.arange(9)[::-1]
    groups=[]
    for j,part in enumerate(['background','excess']):
        w=v[v.part==part].reset_index(drop=True)
        for i,row in w.iterrows():
            point(b,y[i]+.16-j*.32,row,*style[j+1][1:])
            if not j:
                groups.append(f'{row.width:.0f}°' if not row.offset else f'{row.width:.0f}° shift')
    rows(b,y,groups,'Residual with different regional errors','b   Northern sky grouping',(-.023,.068))
    b.axhspan(7.55,8.45,color=RUST,lw=0,alpha=.06)
    legend(f,style,.99)
    save(f,'shell_condition')


def simulation():
    t=read('shell_injection').fillna({'scenario':'null'})
    g=read('shell_poisson')
    f,(a,b)=plt.subplots(1,2,figsize=(11.1,4.6))
    f.subplots_adjust(top=.80,bottom=.16,left=.163,right=.978,wspace=.57)
    sky=['null','measured_even','adaptive_even','shared','aligned']
    cases=['exchangeable','clustered','template_error','shape_change']
    for ax,names,labels,models,title,xlab in [
        (a,sky,['Noise only','Measured even','Adaptive even','Shared with Z1','Aligned'],
            [('cross_primary','Primary',INK,'D'),('remove_both','Remove even',TEAL,'o'),
             ('remove_old','Remove Z1',RUST,'s')],'a   Synthetic temperatures','At least one positive test  [%]'),
        (b,cases,['Exchangeable','Clustering','Wrong counts','Shape change'],
            [('forecast_residual','Pair model',INK,'D'),('one_field_residual','One field',GOLD,'o'),
             ('conditional','Conditional',BLUE,'s')],'b   Synthetic optical marks','Rejection of zero residual  [%]')]:
        y=np.arange(len(names))[::-1]
        for i,(method,label,c,m) in enumerate(models):
            if ax is a:
                sub=t[(t.method==method)&(t.test=='red_B')].set_index('scenario')
                p=sub.loc[names].any_rejection.values
                n=sub.loc[names].draws.values
            else:
                sub=g[g.term==method].set_index('scenario')
                p=sub.loc[names].rejection.values
                n=sub.loc[names].repetitions.values
            ax.errorbar(100.*p,y+.222*(1-i),xerr=100.*np.sqrt(p*(1-p)/n),color=c,fmt=m,ms=5,
                        lw=1.15,label=label,capsize=1.8)
        ax.axvline(5.,lw=1.0,ls='--',color=GREY,alpha=.8)
        rows(ax,y,labels,xlab,title,(-3,105))
        ax.legend(ncol=3,fontsize=8.35,bbox_to_anchor=(.48,1.24),loc='upper center',
                  handletextpad=.15,columnspacing=.66,borderaxespad=.15)
    save(f,'shell_simulation')


def run():
    for draw in [profiles,alternatives,odd_even,forecast,conditioning,simulation]:
        draw()


if __name__=='__main__':
    run()
