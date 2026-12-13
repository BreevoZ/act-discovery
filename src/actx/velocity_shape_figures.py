"""Z17. Joint ACT profile comparisons and their calibration limits."""
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import t as student
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY
from .rank_figures import cross

TICKS=[1.5,2.1,3.,4.5,6.]


def radius(ax):
    cross(ax,False)
    ax.set_xticks(TICKS,['1.5','2.1','3','4.5','6'])
    ax.set_xlim(1.16,6.28)
    ax.set_xlabel('Aperture radius  [arcmin]',labelpad=6)


def stack(ax,d,style,shift,scale=1000.):
    label,color,marker=style
    ax.errorbar(d.radius+shift,d.value*scale,yerr=student.ppf(.975,d.regions-1)*d.se*scale,
                color=color,fmt=marker,capsize=2,ms=5.2,elinewidth=1.15,label=label)


def velocity():
    data=read('velocity_shape_profiles')
    b=data[(data.tag=='lrg')&(data.part=='all')&(data.field=='B')]
    scan=read('velocity_shape_scan')
    scan=scan[(scan.tag=='lrg')&(scan.part=='all')]
    fig,(x,y)=plt.subplots(1,2,figsize=(11.,4.84))
    fig.subplots_adjust(left=.083,right=.981,top=.846,bottom=.17,wspace=.295)
    x.set_title('a   Signed temperature at LRG positions',loc='left',pad=12)
    for proxy,scale,shift,symbol,col in [('s12',12,-.07,'o',RUST),('s48',48,.07,'s',BLUE)]:
        stack(x,b[b.proxy==proxy],(str(scale)+r' $h^{-1}$ Mpc',col,symbol),shift)
    radius(x)
    x.set_ylim(-44,94)
    x.set_ylabel('Blackbody temperature  [nK]')
    x.legend(loc='lower left',handletextpad=.35,borderaxespad=.4)
    y.set_title('b   Compatibility of the two profiles',loc='left',pad=12)
    y.axhspan(.05,.31,alpha=.055,color=TEAL)
    for name,col,label in [('s12_s48_B',BLUE,'Blackbody'),('s12_s48_BT',TEAL,'Joint temperatures')]:
        a=scan[(scan.test==name)&(scan.angle>=0)&(scan.angle<=75)]
        y.plot(np.tan(np.deg2rad(a.angle)),a.p,lw=2.,color=col,label=label)
    y.axhline(.05,color=GREY,lw=1.,ls='--',label='Pointwise 5% threshold')
    y.axvline(1.,color=GREY,lw=.9,alpha=.6,zorder=-5)
    y.set_ylabel('Pointwise p-value')
    y.set_xlim(0.,2.5)
    y.set_ylim(-.004,.302)
    y.set_xlabel('Assumed short-to-long amplitude ratio',labelpad=6)
    y.legend(loc='upper right',fontsize=9.2)
    save(fig,'velocity_shape')


def mixture():
    data=read('velocity_shape_counter')
    profiles=read('velocity_shape_profiles')
    fig,axes=plt.subplots(1,2,figsize=(10.95,5.05),sharey=True)
    fig.subplots_adjust(left=.093,right=.982,top=.79,bottom=.17,wspace=.1)
    styles=[('Original mask',BLUE,'o'),('Strict mask',RUST,'s')]
    for ax,field,title in zip(axes,['B','T'],['a   Blackbody','b   Thermal SZ deprojected']):
        ax.set_title(title,loc='left',pad=11)
        for shift,part,style in zip([-.075,.075],['all','strict'],styles):
            a=profiles[(profiles.tag=='lrg')&(profiles.part==part)&
                       (profiles.proxy=='primary')&(profiles.field==field)]
            stack(ax,a,style,shift)
            d=data[(data.field==field)&(data.part==part)]
            ax.plot(d.radius,1000.*d.model,color=style[1],lw=1.75,ls='--')
        radius(ax)
        ax.set_ylim(-33,87)
    axes[0].set_ylabel('Signed temperature  [nK]')
    handles=[plt.Line2D([],[],marker=m,ms=5.5,ls='',color=c,label=label) for label,c,m in styles]
    handles.append(plt.Line2D([],[],ls='--',c=INK,label='Two-component example'))
    fig.legend(handles=handles,ncol=3,loc='upper center',bbox_to_anchor=(.53,.99))
    save(fig,'velocity_shape_mixture')


def calibration():
    d=read('velocity_shape_coarse')
    w=read('velocity_shape_simulation')
    fig,(x,y)=plt.subplots(1,2,figsize=(11.,4.85))
    fig.subplots_adjust(left=.086,right=.975,bottom=.18,top=.825,wspace=.315)
    x.set_title('a   Fraction rejecting common shape',loc='left',pad=11)
    vals=['common','taper10','taper20','taper75']
    for shift,name,mark,col,title in [(-.09,'s12_s48_B','s',BLUE,'Blackbody'),
                                      (.09,'s12_s48_BT','o',TEAL,'Joint temperatures')]:
        a=w[(w.test==name)&(w.law=='sign')].set_index('scenario').loc[vals]
        x.errorbar(np.arange(4)+shift,100.*a.profile,yerr=196.*a.mcse,fmt=mark,color=col,
                   ms=5.2,capsize=2,lw=1.25,label=title)
    x.axhline(5.,color=GREY,ls='--',lw=.95)
    x.set_ylabel('Rejection frequency  [%]')
    x.set_ylim(0.,13.)
    x.set_xlim(-.43,3.48)
    x.set_xticks(range(4),['0%','10%','20%','75%'])
    x.set_xlabel('Imposed central suppression',labelpad=6)
    x.legend(loc='upper left')
    y.set_title('b   Rejecting the ordinary-stack model',loc='left',pad=11)
    for k,c,s,label in [(10,BLUE,'s','Five apertures'),(2,RUST,'o','1.5′ alone')]:
        a=d[(d.dimension==k)&(d.scenario=='signed_template')]
        y.errorbar(a.regions,100.*a.sign_lower,yerr=196.*a.mcse,fmt=s+'-',color=c,label=label,
                   ms=5.2,capsize=2,lw=1.35)
    y.set_xscale('log')
    y.set_ylim(47.,104.)
    y.set_ylabel('Detection frequency  [%]')
    y.set_xticks([16,27,43,70,216],['16','27','43','70','216'])
    y.minorticks_off()
    y.set_xlabel('Regions in test',labelpad=6)
    y.legend(loc='lower right')
    for ax in [x,y]:
        ax.grid(axis='y',alpha=.12)
    save(fig,'velocity_shape_power')


def run():
    velocity()
    mixture()
    calibration()


if __name__=='__main__':
    run()
