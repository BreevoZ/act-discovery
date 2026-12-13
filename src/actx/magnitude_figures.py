"""Z18. Matched slopes, precision recovery and stress tests of regional inference."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY,lookup,legend,whisker
from .rank_figures import cross

MODELS=['matched','redshift','trend','survey','environment','combined','all']
NAMES=['Initial match','Redshift','Redshift + |q|','Survey','Neighbors','Survey + trends','All controls']


def formatting(ax,y,labels=True):
    ax.tick_params(axis='y',length=0,pad=7)
    ax.spines['left'].set_visible(False)
    ax.set_ylim(-.68,y[0]+.68)
    ax.set_yticks(y,NAMES if labels else ['']*len(y))


def precision():
    support=read('magnitude_galaxy_support')
    x=support[support['mode']=='main'].set_index('model').loc[MODELS]
    t=read('magnitude_galaxy_values')
    b=t[(t['mode']=='main')&(t.field=='B')&(t.radius==1.5)&(t.width==6)]
    fig,(left,right)=plt.subplots(1,2,figsize=(11.1,5.45),gridspec_kw={'width_ratios':[.9,1.15]})
    fig.subplots_adjust(left=.156,right=.978,top=.81,bottom=.135,wspace=.14)
    y=np.arange(len(x))[::-1]
    base=x.bin_exposure.iloc[0]
    styles=[('Bin means',RUST,'s'),('Individual galaxies',BLUE,'o')]
    for i in (0,6):
        for ax in (left,right):
            ax.axhspan(y[i]-.45,y[i]+.45,color=BLUE,alpha=.05,zorder=-8,lw=0)
    left.hlines(y,100.*x.bin_exposure/base,100.*x.exposure/base,color=GREY,lw=1.45,alpha=.7)
    for (label,color,mark),key,which,d in zip(styles,['bin_exposure','exposure'],['bin','galaxy'],[-.15,.15]):
        left.scatter(100.*x[key]/base,y,marker=mark,color=color,s=38,edgecolor='white',lw=.6,zorder=4)
        for j,model in enumerate(MODELS):
            r=lookup(b,kind=which,model=model)
            whisker(right,y[j]+d,r,color,mark,1000.)
    formatting(left,y)
    formatting(right,y,False)
    left.set_xlim(0,107)
    left.set_xticks([0,20,40,60,80,100])
    left.grid(axis='x',alpha=.14)
    left.set_xlabel('Relative information under equal noise  [%]',labelpad=8)
    left.set_title('a   Proxy weight retained',loc='left',pad=9)
    cross(right)
    right.set_xlim(-49,79)
    right.set_xlabel('Temperature slope  [nK per q unit]',labelpad=8)
    right.set_title('b   LRG blackbody response at 1.5′',loc='left',pad=9)
    legend(fig,styles,top=.984)
    save(fig,'magnitude_precision')


def location():
    a=read('velocity_magnitude_values')
    a=a[(a.tag=='lrg')&(a.variant=='main')&(a.method=='matched')]
    b=read('magnitude_shift_profiles')
    b=b[(b['mask']=='usual')&(b.field=='B')&(b.radius==1.5)]
    fig,(left,right)=plt.subplots(1,2,figsize=(11.2,4.92),gridspec_kw={'width_ratios':[1.,1.27]})
    fig.subplots_adjust(left=.077,right=.98,top=.845,bottom=.163,wspace=.28)
    cross(left,False)
    for field,offset,c,m,label in [('B',-.07,BLUE,'o','Blackbody'),('tsznull',.07,TEAL,'s','Thermal SZ deprojected')]:
        d=a[a.field==field]
        left.errorbar(d.radius+offset,d.value*1000.,yerr=student.ppf(.975,d.regions-1)*d.se*1000.,
                      fmt=m,color=c,ms=5,capsize=2,lw=1.15,label=label)
    left.set_title('a   Matched LRG temperatures',loc='left',pad=10)
    left.set_xticks([1.5,2.1,3.,4.5,6.],['1.5','2.1','3','4.5','6'])
    left.set_xlabel('Aperture radius  [arcmin]',labelpad=7)
    left.set_ylabel('Slope  [nK per q unit]',labelpad=5)
    left.set_xlim(1.15,6.3)
    left.margins(y=.18)
    left.legend(loc='lower left')
    cross(right,False)
    near=lookup(b,offset='near')
    far=lookup(b,offset='far')
    central=lookup(a,field='B',radius=1.5)
    for i,t in enumerate([central,near,far]):
        y=t.value if not i else t['shift']
        se=t.se if not i else t.shift_se
        right.errorbar(-3.6+i,y*1000.,yerr=student.ppf(.975,t.regions-1)*se*1000.,
                       fmt='D',color=BLUE if not i else INK,capsize=2.6,lw=1.4,ms=5.)
    shifts=b[~b.offset.isin(['near','far'])].copy()
    offsets=shifts.offset.astype(int).values
    labels=np.unique(abs(offsets))
    for sign,c,m,name in [(-1,RUST,'<','West'),(1,TEAL,'>','East')]:
        msk=offsets*sign>0
        d=shifts[msk]
        j=np.searchsorted(labels,abs(offsets[msk]))
        right.errorbar(j+sign*.13,d['shift']*1000.,yerr=student.ppf(.975,d.regions-1)*d.shift_se*1000.,
                       fmt=m,color=c,capsize=1.,lw=.85,ms=4.3,label=name)
    right.axvline(-.8,color=GREY,lw=.8,alpha=.6)
    ticks=[0,3,6,9,12,15]
    right.set_xticks([-3.6,-2.6,-1.6]+ticks,['Center','Near','Far']+[str(i) for i in labels[ticks]],rotation=40,ha='right')
    right.set_ylim(-61,73)
    right.set_title('b   Blackbody at displaced positions, 1.5′',loc='left',pad=10)
    right.set_xlabel('Absolute RA displacement  [arcmin, discrete offsets]',labelpad=5)
    right.set_ylabel('Slope  [nK per q unit]')
    right.legend(ncol=2,loc='upper right')
    save(fig,'magnitude_location')


def calibration():
    t=read('magnitude_simulation')
    t=t[(t.model=='normal')&(t.channel=='B_1.5')]
    off=read('magnitude_spatial')
    off=off[(off.width==18)&(off.grid==0)]
    fig,(x,y)=plt.subplots(1,2,figsize=(10.8,4.85))
    fig.subplots_adjust(left=.085,right=.98,top=.846,bottom=.175,wspace=.28)
    x.axhline(5.,color=GREY,lw=1.,ls='--')
    for width,color,marker in [(6,RUST,'s'),(18,BLUE,'o')]:
        d=t[t.width==width]
        err=1.96*np.sqrt(d.any_false*(1.-d.any_false)/d.draws)
        x.errorbar(d.rho*100.,d.any_false*100.,yerr=err*100.,color=color,marker=marker,capsize=2,label=f'{width}° errors')
    x.set_xticks([0,5,15,30])
    x.set_ylim(0,23)
    x.set_xlabel('Variance coherent within 18° groups  [%]',labelpad=7)
    x.set_ylabel('Any false positive  [%]')
    x.set_title('a   Four-temperature test in simulations',loc='left',pad=10)
    x.legend(loc='upper left')
    y.axhline(1.,color=GREY,ls='--',lw=1.)
    for j,(mask,label,col) in enumerate([('usual','Original mask',BLUE),('strict','Strict mask',TEAL)]):
        for i,ch in enumerate(['B_1.5','B_2.1','T_1.5','T_2.1']):
            a=off[(off['mask']==mask)&(off.channel==ch)].sort_values('offset')
            k=i+(2*j-1)*.145
            jitter=np.random.default_rng(7812).uniform(-.08,.08,len(a))
            y.scatter(k+jitter,a.ratio_raw,color=col,s=10,alpha=.4,lw=0)
            y.scatter(k,a.ratio_raw.mean(),marker='D',color=col,s=48,edgecolor='white',lw=.8,
                      label=label if i==0 else None,zorder=4)
    y.set_title('b   Spatial covariance on the displaced sky',loc='left',pad=10)
    y.set_ylabel('Variance ratio, 18° / 6°')
    y.set_xticks(range(4),['B 1.5′','B 2.1′','T 1.5′','T 2.1′'])
    y.set_xlabel('Temperature map and aperture radius',labelpad=7)
    y.set_xlim(-.48,3.48)
    y.set_ylim(0.,max(2.5,off.ratio_raw.max()+.48))
    y.legend(loc='upper left',ncol=2,handletextpad=.35,columnspacing=1.2)
    save(fig,'magnitude_calibration')


if __name__=='__main__':
    precision()
    location()
    calibration()
