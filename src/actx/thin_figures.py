"""Z35. Thinning, angular support and direct validation in complementary catalogs."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from .completeness_figures import read,save,BLUE,TEAL,RUST,INK,GREY,lookup,legend
from .shell_figures import rows
from .square_figures import interval
from .rank_figures import cross

SUPPORT=[('60′ fit',BLUE,'o'),('3.7′ fit',RUST,'s')]
PRODUCTS=[('Ordinary y',BLUE,'o'),('One CIB constraint',TEAL,'s')]


def effects():
    t=read('thin_transfer_signal')
    t=t[(t.field=='y4')&(t['case']=='main')&(t.width==6)]
    fig,(a,b)=plt.subplots(1,2,figsize=(11.75,4.68))
    fig.subplots_adjust(left=.08,right=.98,top=.88,bottom=.16,wspace=.56)
    a.set_title('a   Which galaxies enter the templates?',loc='left',pad=11)
    a.axvline(.5,color=GREY,lw=.9,alpha=.55,ls='--')
    for k,label,c,m in [('shared','Same draw as optical pairs',BLUE,'o'),
                         ('independent','Independent draw',TEAL,'s')]:
        q=t[(t.model=='base')&(t.term==k)].sort_values('p')
        p=q.p.to_numpy()
        val=q.value.to_numpy()*1000.
        err=q.se.to_numpy()*1000.*student.ppf(.975,215)
        a.plot(p,val,c=c,lw=1.9,marker=m,ms=5.9,mec='white',mew=.65,label=label)
        a.fill_between(p,val-err,val+err,color=c,lw=0,alpha=.15)
    a.legend(loc='lower right',handlelength=1.4)
    a.set(xlim=(.16,1.035),ylim=(0.,5.78),xlabel='Probability of retaining each galaxy',
          ylabel=r'Predicted pair statistic   [$10^{-9}$ in y]')
    a.set_xticks([.2,.35,.5,.65,.8,.9,1.],['.2','.35','.5','.65','.8','.9','1'])
    y=[4.2,3.,1.8,.2]
    for j,(name,c,m) in enumerate(SUPPORT):
        for term,level in zip(['refit','reuse_neighbor','reuse_anchor','change'],y):
            val=lookup(t,term=term,p=.5,model=['base','short'][j])
            interval(b,level+.15-.3*j,val,c,m)
        b.plot([],[],color=c,marker=m,ls='none',ms=5.5,label=name)
    b.axhspan(-.25,.65,lw=0,color=GREY,alpha=.085)
    rows(b,y,['Refit only','Reuse neighbor','Reuse anchor','Net change'],
         r'Change from full sample   [$10^{-9}$ in y]','b   At half retention',(-2.52,2.52))
    b.set_ylim(-.37,5.42)
    b.legend(loc='upper center',ncol=2,handlelength=.8,handletextpad=.5)
    save(fig,'thin_effects')


def support():
    q=read('thin_scan_simultaneous')
    fig,(x,y)=plt.subplots(1,2,figsize=(11.9,4.9))
    fig.subplots_adjust(left=.093,right=.979,top=.87,bottom=.167,wspace=.33)
    q=q[q.width==6]
    for k,(ax,fields,styles,title) in enumerate([
        (x,['y4','cib4'],PRODUCTS,'a   ACT+Planck sky'),
        (y,['core'],[('Identical 1.6′ disks',RUST,'D')],'b   Fixed additive sky')]):
        cross(ax,False)
        for j,(field,(name,c,m)) in enumerate(zip(fields,styles)):
            z=q[q.field==field].sort_values('radius')
            if k:
                z=z[z.radius>=1.6]
            val=z.value.to_numpy()*1000.
            ang=z.radius.to_numpy()*(1.+.026*(2*j-1)) if not k else z.radius.to_numpy()
            ax.errorbar(ang,val,yerr=z.se.to_numpy()*z.cutoff.to_numpy()*1.e3,
                 fmt=m+'-',ms=5.8,color=c,capsize=2.4,mec='white',mew=.68,lw=1.25,
                 elinewidth=1.05,label=name)
        ax.set_xscale('log')
        ax.set_xlim(.67,72.)
        ax.set_xticks([.8,1.6,2.5,3.7,5.5,8,12,18,26,40,60],
                 ['.8','1.6','2.5','3.7','5.5','8','12','18','26','40','60'])
        ax.tick_params(axis='x',which='minor',bottom=False)
        ax.set_xlabel('Maximum fitted radius   [arcmin]',labelpad=7)
        ax.set_ylabel(r'Half minus full prediction   [$10^{-9}$ in y]')
        ax.set_title(title,loc='left',pad=12)
        ax.legend(loc='best',handlelength=1.3)
    save(fig,'thin_support')


def steps():
    q=read('thin_scan_tracks')
    v=q[(q.kind=='step')&(q.field=='common')&(q.edge<=q.radius)]
    t=read('thin_scan_simultaneous')
    t=t[(t.field=='common')&(t.width==6)]
    labels=sorted(v.radius.unique())
    img=np.full((len(labels),len(labels)),np.nan)
    strong=[]
    for _,row in v.iterrows():
        j,i=[labels.index(r) for r in [row.radius,row.edge]]
        img[i,j]=1.e3*row.residual
        z=lookup(t,radius=row.radius,edge=row.edge)
        if z.lower*z.upper>0.:
            strong.append((j,i))
    fig,(a,b)=plt.subplots(1,2,figsize=(11.75,5.62),gridspec_kw={'width_ratios':[1.16,1.]})
    fig.subplots_adjust(left=.08,right=.982,top=.877,bottom=.164,wspace=.43)
    mx=np.nanmax(abs(img))
    im=a.imshow(img,origin='lower',cmap='RdBu_r',interpolation='nearest',vmin=-mx,vmax=mx)
    if strong:
        a.scatter(*np.array(strong).T,marker='o',s=10,edgecolor='white',linewidth=.4,c=INK)
    names=[('%g'%r).lstrip('0') for r in labels]
    a.set_xticks(range(len(labels)),names)
    a.set_yticks(range(len(labels)),names)
    a.tick_params(axis='both',labelsize=8.5,length=0,pad=6)
    a.set_ylabel('Injected disk radius   [arcmin]')
    a.set_xlabel('Maximum fitted radius   [arcmin]',labelpad=8)
    a.set_title('a   Equal brightness at all redshifts',loc='left',pad=13)
    a.text(.026,.94,'Dots mark changes outside\nthe simultaneous null band',
           transform=a.transAxes,va='top',color=GREY,fontsize=9)
    cb=fig.colorbar(im,ax=a,fraction=.04,pad=.04)
    cb.set_label(r'Residual at half retention   [$10^{-9}$ in y]',labelpad=8)
    d=read('thin_scan_bounds')
    for j,(key,label,color) in enumerate([('separate','Different profiles by redshift',BLUE),
                                           ('common','One common profile',RUST)]):
        sample=d[(d.span==key)&(d.positive==1)].sort_values('radius')
        angle=sample.radius.to_numpy()
        low=sample.frac_min.to_numpy()*100.
        high=sample.frac_max.to_numpy()*100.
        b.fill_between(angle,low,high,alpha=.14,lw=0,color=color)
        b.plot(angle,high,color=color,lw=1.7,label=label)
        b.plot(angle,low,color=color,lw=1.7)
    cross(b,False)
    b.set_xscale('log')
    b.set_xticks(labels,names)
    b.tick_params(axis='x',which='minor',bottom=False)
    b.set_title('b   Nonincreasing profiles',loc='left',pad=13)
    b.set_xlabel('Maximum fitted radius   [arcmin]',labelpad=8)
    b.set_ylabel('Residual / input response   [%]')
    b.legend(handlelength=1.3,loc='lower left',fontsize=9)
    save(fig,'thin_profiles')


def simulation():
    t=read('thin_mc_draws')
    v=read('thin_mc_check')
    labels=[('y4','Ordinary y'),('cib4','One CIB constraint'),('core','1.6′ disk'),
            ('extended','4′ Gaussian'),('low_bright','Stronger at low z'),
            ('high_bright','Stronger at high z'),('broad','Broad profile')]
    fig,(a,b)=plt.subplots(1,2,figsize=(11.82,5.17))
    fig.subplots_adjust(left=.188,right=.98,top=.81,bottom=.15,wspace=.25)
    legend(fig,SUPPORT)
    y=[7.2,6.2,4.7,3.7,2.7,1.7,.7]
    for j,(name,c,m) in enumerate(SUPPORT):
        key=['base','short'][j]
        for tick,(f,_) in zip(y,labels):
            line=t[(t.model==key)&(t.field==f)]
            pos=tick+.145-.29*j
            known=lookup(v,model=key,field=f,term='change')
            for ax,term in [(a,'change'),(b,'fit_difference')]:
                x=line[line.term==term].groupby('draw').value.mean().to_numpy()
                if term=='change':
                    x=x-known.analytic
                x=x*1.e3
                ax.plot(x,np.full(len(x),pos),'.',color=c,alpha=.27,ms=5,zorder=2)
                se=x.std(ddof=1)/np.sqrt(len(x))
                ax.errorbar(x.mean(),pos,xerr=student.ppf(.975,len(x)-1)*se,
                        color=c,fmt=m,mec='white',mew=.6,ms=5.5,capsize=2.3,lw=1.25,zorder=4)
    for ax in [a,b]:
        ax.axhline(5.46,color=GREY,alpha=.35,lw=.8)
        mx=max(abs(u) for u in ax.get_xlim())
        ax.set_xlim(-mx,mx)
    rows(a,y,[n for _,n in labels],r'Draws minus expectation   [$10^{-9}$ in y]',
                   'a   Coefficients fixed at the average optimum')
    rows(b,y,['']*len(y),r'Refitted minus fixed   [$10^{-9}$ in y]',
                   'b   Extra effect of refitting every draw')
    save(fig,'thin_simulation')


if __name__=='__main__':
    effects()
    support()
    steps()
    simulation()
