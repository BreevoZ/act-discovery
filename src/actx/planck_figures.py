"""X and Y. Footprints, signed contrasts, search costs, sensitivities and transfer checks."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from .rank_figures import read,cross,mark,BLUE,RUST,TEAL,INK,GREY,save
from .planck_io import FOLDER
from .transfer_grid import PATH
from .tomo_maps import read as original

LONG=r'$10^3\,\Delta\kappa_{\rm long}$'
ORDERS=['M','M_at_B','B_at_M']
SHORT=[r'$m$',r'$m$ at balanced $B$',r'$B$ at balanced $m$']


def panel(ax,title):
    ax.set_title(title,loc='left',pad=10)


def sky():
    # Show occupied sky, not the squared area of an RA/Dec rectangle.
    u=pd.read_csv(FOLDER/'sample.csv',usecols=['ra','dec','cohort','joint','distant'])
    q=u[u.cohort=='main']
    g=pd.read_csv(PATH/'grid.csv',usecols=['ra','dec','res'])
    g=g[g.res==256]
    _,b,_=original()
    fg=plt.figure(figsize=(10.1,3.64))
    fg.subplots_adjust(left=.045,right=.987,bottom=.15,top=.95,wspace=.15)
    data=[[(q[q.joint],BLUE,'ACT and Planck'),(q[q.distant],TEAL,'Planck beyond ACT')],
          [(b,BLUE,'ACT calibration'),(g,TEAL,'Planck evaluation')]]
    for j,title in enumerate(['a   Optical targets at 0.70 < z ≤ 1.10','b   Uniform directions in DESI coverage']):
        ax=fg.add_subplot(1,2,j+1,projection='mollweide')
        ax.set_facecolor('#f5f8fa')
        for f,color,label in data[j]:
            ax.scatter(np.deg2rad(180.-f.ra),np.deg2rad(f.dec),s=.23 if j==0 else .68,c=color,
                       marker='.',lw=0,rasterized=True)
        ticks=np.arange(-120,180,60)
        ax.set(xticks=np.deg2rad(ticks),xticklabels=[str(int(180-k))+'°' for k in ticks],
               yticks=np.deg2rad([-60,-30,30,60]),yticklabels=['−60°','−30°','30°','60°'])
        ax.tick_params(axis='both',labelsize=8,pad=2)
        for label in ax.get_xticklabels():
            label.set_bbox(dict(facecolor='white',alpha=.78,lw=0,pad=.4))
        ax.grid(alpha=.33,lw=.6,ls=':')
        ax.spines['geo'].set_color(GREY)
        ax.spines['geo'].set_linewidth(.6)
        panel(ax,title)
        ax.legend(handles=[Patch(color=c,label=lab) for f,c,lab in data[j]],loc='lower center',
                  bbox_to_anchor=(.5,-.24),ncol=2,handlelength=1.15)
    save(fg,'pr4_sky')


def primary():
    s=read('pr4_primary').set_index(['sample','ordering','area'])
    fig,ax=plt.subplots(1,2,figsize=(9.65,5.6),width_ratios=[1.34,1.],sharey=True,layout='constrained')
    positions=[]
    labels=[]
    for j,(sample,name) in enumerate([('main','Photo  0.70–1.10'),('early_spec','Spec  0.40–0.70'),
                                     ('early_photo','Photo  0.40–0.70')]):
        for i,(rank,txt) in enumerate(zip(ORDERS,SHORT)):
            y=-4.45*j-i*1.17
            positions.append(y)
            labels.append(txt)
            a=s.loc[sample,rank,'distant']
            b=s.loc[sample,rank,'joint']
            mark(ax[0],a.value,a.se,y+.25,TEAL,'D',1.e3)
            mark(ax[0],b.value,b.se,y,RUST,'o',1.e3,True)
            mark(ax[0],b.baseline_long_beam,b.baseline_long_beam_se,y-.25,BLUE,'s',1.e3)
            mark(ax[1],b.gap,b.gap_se,y,INK,'o',1.e3)
        for h in ax:
            if j==0:
                h.axhspan(-2.9,.99,color=BLUE,alpha=.048,lw=0)
            h.axhline(-4.45*j+1.03,color=GREY,lw=.55,alpha=.47)
        ax[0].text(.02,-4.45*j+.8,name,transform=ax[0].get_yaxis_transform(),
                   fontsize=9.1,weight='bold',va='center')
    for h in ax:
        cross(h)
        h.set(yticks=positions,yticklabels=labels,ylim=(-11.9,1.16),xlabel=LONG)
        h.spines['left'].set_visible(False)
        h.tick_params(axis='y',length=0,pad=5)
    ax[0].set(xlim=(-2.8,2.7),xticks=np.arange(-2,3))
    ax[1].set(xlim=(-2.,2.7),xticks=np.arange(-2,3))
    panel(ax[0],'a   High minus low rank')
    panel(ax[1],'b   Planck minus ACT on shared sky')
    fig.legend(handles=[Line2D([],[],color=c,marker=m,mfc=fc,ls='',ms=5.5,label=l) for c,m,fc,l in
                [(TEAL,'D',TEAL,'Planck beyond ACT'),(RUST,'o','white','Planck on shared sky'),
                 (BLUE,'s',BLUE,'ACT on shared sky')]],ncol=3,loc='outside lower center')
    save(fig,'pr4_orders')


def scan():
    s=read('pr4_scan_joint').query('field=="MV" & direction=="M"')
    q=read('pr4_scan_gaussian').query('field=="MV" & direction=="M"')
    cases=[(s,'Regional signs',BLUE,'-','p_full'),(q[q.noise=='isotropic'],'Isotropic sky',RUST,'--','p_scan'),
           (q[q.noise=='modulated'],'Modulated sky',TEAL,':','p_scan')]
    fig,axes=plt.subplots(1,2,figsize=(9.6,3.8),layout='constrained')
    for j,(a,name,c,line,prob) in enumerate(cases):
        m=a[a.band.str.isdigit()]
        x=m.band.astype(int)
        axes[0].plot(x,m.t,c=c,ls=line,label=name,lw=1.85)
        axes[1].plot(x,m[prob],c=c,ls=line,lw=1.85)
        i=m[prob].idxmin()
        if j<2:
            for h,var in zip(axes,['t',prob]):
                h.plot(int(m.band.loc[i]),m.loc[i,var],marker='o',c=c,ms=5)
    for h,k in zip(axes,['a   Pooled instrument difference','b   After searching all 591 contrasts']):
        h.set(xlim=(145,605),xticks=[150,200,300,400,500,600],xlabel=r'Upper cutoff $L_{\max}$')
        h.grid(axis='y',alpha=.13)
        panel(h,k)
    axes[0].set(ylabel='Standardized Planck minus ACT',ylim=(-.8,4.3))
    axes[0].axhline(0,lw=.7,c=GREY)
    axes[0].legend(loc='lower right')
    axes[1].set(yscale='log',ylim=(.0098,1.2),yticks=[.01,.02,.05,.1,.2,.5,1.],
                yticklabels=['0.01','0.02','0.05','0.10','0.20','0.50','1.00'],ylabel='Adjusted probability')
    axes[1].axhline(.05,c=GREY,lw=.9,ls='-.')
    axes[1].text(595,.043,'0.05',ha='right',va='top',color=GREY,fontsize=9)
    save(fig,'pr4_scan')



def sensitivity():
    e=read('pr4_edges')
    z=e[(e['sample']=='main')&(e.area=='distant')&(e.kind=='rematch')&(e.field=='MV_long')&
        (e.component=='far')]
    q=e[(e['sample']=='pooled')&(e.kind=='fixed')&(e.cut==60)]
    fig,axes=plt.subplots(1,2,figsize=(9.65,3.8),layout='constrained')
    ax=axes[0]
    base=read('pr4_primary').query('sample=="main" & area=="distant"').set_index('ordering')
    for i,(k,c,m) in enumerate(zip(ORDERS,[INK,TEAL,RUST],['o','D','s'])):
        v=z[z.ordering==k]
        b=base.loc[k]
        x=np.r_[0,v.cut]+(i-1)*1.7
        val=np.r_[b.value,v.value]*1.e3
        sd=np.r_[b.se,v.se]*1.e3
        ax.errorbar(x,val,yerr=sd,fmt=m+'-',capsize=2.5,lw=1.1,ms=4.9,c=c,label=SHORT[i])
    cross(ax,False)
    ax.set(xticks=[0,15,30,45,60],xticklabels=['None','15′','30′','45′','60′'],
           xlabel='Required clearance from PR4 holes',ylabel=LONG,ylim=(-2.23,2.05))
    panel(ax,'a   Planck beyond ACT')
    ax.legend(loc='upper left',fontsize=8.4,handlelength=1.15,columnspacing=1.05,ncol=3)
    ax=axes[1]
    for i,(key,txt,c,m) in enumerate([('baseline','ACT',BLUE,'s'),('MV','Planck',RUST,'o'),
                                      ('gap','Planck minus ACT',INK,'D')]):
        a=q[q.field==key+'_330'].set_index('component').loc[['far','one','both','both-far']]
        ax.errorbar(np.arange(4)+(i-1)*.17,a.value*1.e3,yerr=a.se*1.e3,fmt=m,ls='',lw=1.3,
                    c=c,ms=5,mfc='white' if i==1 else c,capsize=2.4,label=txt)
    cross(ax,False)
    ax.axvline(2.5,color=GREY,alpha=.38,lw=.8)
    ax.set(xticks=np.arange(4),xticklabels=['Neither','One','Both','Both minus\nneither'],xlim=(-.46,3.5),
           ylabel=r'$10^3\,\Delta\kappa_{330}$',xlabel='Endpoints within 60′ of a hole',ylim=(-1.34,1.34))
    ax.legend(loc='upper left',ncol=3,columnspacing=.75,fontsize=8.5,handlelength=1.)
    panel(ax,'b   Shared sky, original pair weights')
    save(fig,'pr4_masks')


def offsets():
    a=read('pr4_lags')
    q=a[(a.ordering=='B_at_M')&(a.band=='long')&(a['sample']=='main')]
    b=read('pr4_both').query('region=="both" & ordering=="B_at_M" & band=="long"')
    fig,axes=plt.subplots(1,2,figsize=(9.65,3.68),layout='constrained',width_ratios=[1.55,1.])
    ax=axes[0]
    for area,k,c,title in [('joint','baseline',BLUE,'ACT'),('joint','MV',RUST,'Planck, shared sky'),
                            ('distant','MV',TEAL,'Planck beyond ACT')]:
        v=q[(q.field==k)&(q.area==area)]
        ax.plot(v.offset,v.t,color=c,lw=1.4,label=title)
    z=q.critical.iloc[0]
    ax.axhspan(-z,z,lw=0,color=GREY,alpha=.073,zorder=-5)
    ax.axvline(4.,ymax=.85,lw=1.,ls=':',c=INK)
    ax.text(4.1,3.45,'4°',fontsize=9,color=INK)
    cross(ax,False)
    ax.set(xlabel='Right ascension shift [degrees]',ylabel='Standardized east minus west',
           xlim=(0.,10.),ylim=(-4.65,5.85),xticks=[0,2,4,6,8,10],yticks=[-4,-2,0,2,4])
    ax.legend(loc='upper left',ncol=3,handlelength=1.4,columnspacing=1.,fontsize=8.35)
    panel(ax,'a   Dense shift scan, original targets')
    ax=axes[1]
    for i,(key,c,m,txt) in enumerate([('baseline',BLUE,'s','ACT'),('MV',RUST,'o','Planck')]):
        v=b[(b.area=='joint')&(b.field==key)].set_index('sample').loc[
            ['main','early_spec','early_photo','late_photo']]
        ax.errorbar(v.delta*1000,-np.arange(4)+(1-2*i)*.125,xerr=v.se*1000,fmt=m,ms=5,
                    mfc=c if i==0 else 'white',c=c,lw=1.25,capsize=2.5,label=txt)
    cross(ax)
    ax.set(yticks=-np.arange(4),yticklabels=['Main','Early spec','Early photo','Late photo'],
           xlabel=r'East minus west  [$10^3\,\Delta\kappa_{\rm long}$]',xlim=(-3.,4.1),ylim=(-3.6,1.17))
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)
    ax.legend(ncol=2,loc='upper left',fontsize=8.7)
    panel(ax,'b   Common coverage at ±4°')
    save(fig,'pr4_shifts')


def transfer():
    a=read('transfer_primary').set_index(['cohort','quantity'])
    c=read('transfer_area_refits').query('width==6').set_index(['region','quantity'])
    r=read('transfer_area').set_index(['variant','quantity'])
    f,axes=plt.subplots(1,2,figsize=(9.55,3.92),width_ratios=[.98,1.16],layout='constrained')
    ax=axes[0]
    for j,(q,c1,sy,label) in enumerate([('actual',TEAL,'o','Planck'),('predicted',BLUE,'s','ACT-trained forecast'),
                                      ('residual',RUST,'D','Residual')]):
        for i,k in enumerate(['photo','spec']):
            v=a.loc[k,q]
            ax.errorbar(v.value*1.e3,-i+.21*(1-j),xerr=v.se*1.e3,fmt=sy,c=c1,capsize=2.8,ms=5.3,
                        label=label if i==0 else None)
    panel(ax,'a   Signed pair differences')
    ax.legend(loc='upper left',fontsize=8.7)
    ax.set(yticks=[-1.,0.],yticklabels=['Spec','Photo'],ylim=(-1.6,1.15),
           xlim=(-6.5,1.05),xticks=[-6,-4,-2,0],xlabel=LONG)
    ax=axes[1]
    rows=[('Photo pairs',a.loc['photo','gain'],TEAL),('Spec pairs',a.loc['spec','gain'],TEAL),
          ('Uniform, beyond ACT',r.loc['base','gain'],BLUE),('Uniform, shared',c.loc['joint','gain'],BLUE),
          ('Low band, beyond',r.loc['band_low','gain'],INK),('Middle band, beyond',r.loc['band_middle','gain'],INK),
          ('Split correction',r.loc['cross_gram','gain'],GREY)]
    for j,(txt,v,col) in enumerate(rows):
        key='se' if 'se' in v else 'jackknife'
        mark(ax,v.value,v[key],-j,col,'o' if j<2 else 's',100.,j>=4)
    ax.axhspan(-3.5,-1.5,color=BLUE,alpha=.06,lw=0)
    ax.set(yticks=-np.arange(len(rows)),yticklabels=[h[0] for h in rows],ylim=(-6.58,.56),xlim=(-1.8,6.),
           xlabel='Reduction of squared error [%]',xticks=[-1,0,1,2,3,4,5,6])
    panel(ax,'b   Prediction accuracy')
    for ax in axes:
        cross(ax)
        ax.tick_params(axis='y',length=0)
        ax.spines['left'].set_visible(False)
    save(f,'pr4_transfer')


def run():
    sky()
    primary()
    scan()
    sensitivity()
    offsets()
    transfer()


if __name__=='__main__':
    run()
