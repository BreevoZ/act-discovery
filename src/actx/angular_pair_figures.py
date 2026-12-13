"""Z23. Angular neighbor slopes, wave gain and noise calibration."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY,lookup,legend
from .shell_figures import point,rows

CASES=['primary','tight','clear','wide','gap','edge','strong','strict']
LABELS=['Primary  4.5–8′','2.5–4.5′','6.1–10′','8–12′','Larger radial gap',
        'No reuse penalty','4× reuse penalty','Wide clearance']
STYLE=[('Radial controls',BLUE,'o'),('Also fit a mean by sign in each stratum',RUST,'s')]


def scores():
    t=read('angular_pair_estimates')
    t=t[(t.width==6)&(t.radius==1.5)]
    den=read('angular_pair_density')
    y=[9.6,8.6,7.6,6.6,5.6,4.6,3.6,2.6,1.,0.]
    f,axes=plt.subplots(1,2,figsize=(10.78,5.91))
    f.subplots_adjust(left=.174,right=.977,top=.831,bottom=.119,wspace=.12)
    for i,(ax,field,title,xlim) in enumerate(zip(axes,['B','T'],
             ['a   Blackbody temperature','b   Thermal SZ deprojected'],[(-6,67),(-96,112)])):
        ax.axhspan(y[0]-.49,y[0]+.49,facecolor=BLUE,alpha=.08,lw=0)
        ax.axhline(1.8,lw=.8,c=GREY,alpha=.55)
        for j,method in enumerate(['radial','sign']):
            shift=.18-.36*j
            for name,yi in zip(CASES,y):
                point(ax,yi+shift,lookup(t,field=field,method=method,case=name),*STYLE[j][1:],1000.)
            for name,yi in zip(['sparse','dense'],y[-2:]):
                point(ax,yi+shift,lookup(den,method=method,group=name,field=field),*STYLE[j][1:],1000.)
        labels=LABELS+['Sparse regions','Dense regions'] if i==0 else ['']*len(y)
        rows(ax,y,labels,'1.5′ slope  [nK per proxy unit]',title,xlim)
    legend(f,STYLE)
    save(f,'angular_pair_scores')


def locality():
    g=read('angular_pair_support')
    w=read('angular_pair_wave')
    w=w[w.case=='primary']
    p=read('patch_wave')
    p=p[(p['sample']=='original')&(p['shift']==0)&(p.patch==15)].sort_values('wavelength')
    f,(a,b)=plt.subplots(1,2,figsize=(10.9,4.34))
    f.subplots_adjust(left=.073,right=.978,top=.778,bottom=.166,wspace=.25)
    for key,(title,color,m) in zip(['radial','sign'],STYLE):
        v=g[g.method==key]
        a.scatter(v.angular,100*v.share,c=color,marker=m,s=30)
        for j,case in enumerate(CASES[:4]):
            s=lookup(v,case=case)
            label=['4.5–8′','2.5–4.5′','6.1–10′','8–12′'][j]
            a.annotate(label,(s.angular,100*s.share),xytext=((-24,15) if j==0 else (4,7 if j!=2 else -14)),
                       arrowprops=({'arrowstyle':'-','lw':.5,'color':color} if j==0 else None),
                       textcoords='offset points',fontsize=8.5,c=color)
        q=w[w.method==key].sort_values('wavelength')
        np.testing.assert_array_equal(q.wavelength,p.wavelength)
        b.plot(range(len(q)),q.rms.values/p.reference.values,lw=1.5,marker=m,c=color,ms=5.6)
    a.set_xlim(1.35,9.94)
    a.set_ylim(10,103)
    a.set_xlabel('Angular bias bound per unit gradient  [arcmin]',labelpad=6)
    a.set_ylabel('Equal-noise information retained  [%]')
    a.set_title('a   Locality and statistical cost',loc='left',pad=11)
    a.grid(alpha=.16)
    x=np.arange(len(p))
    b.axhline(1.,lw=.94,ls='--',color=GREY)
    b.plot(x,p.relative,color=INK,marker='D',ms=4.9,lw=1.35)
    b.set_xticks(x,[f'{v:g}′' for v in p.wavelength])
    b.set_ylabel('RMS gain / original LRG gain')
    b.set_xlabel('Minimum local wavelength',labelpad=6)
    b.set_ylim(bottom=0.)
    b.set_title('b   Smooth angular contamination',loc='left',pad=11)
    b.grid(axis='y',alpha=.16)
    legend(f,STYLE+[('15′ patch fit',INK,'D')])
    save(f,'angular_pair_locality')


def noise():
    t=read('angular_pair_noise')
    f,(a,b)=plt.subplots(1,2,figsize=(10.95,4.3))
    f.subplots_adjust(left=.138,right=.979,top=.776,bottom=.172,wspace=.19)
    style=[('Independent galaxy noise',BLUE,'o'),('25% variance shared in 7.5′ patches',RUST,'s')]
    x=np.arange(4)[::-1]
    for j,(case,(_,color,m)) in enumerate(zip(['independent','patch'],style)):
        for i,error in enumerate(['correct','region','galaxy','edge']):
            row=lookup(t,method='radial',field='B',scenario=case,error=error)
            y=x[i]+(.122 if j==0 else -.122)
            a.scatter(row.se/row.exact_sd,y,color=color,marker=m,s=34,zorder=3)
            p=row.any_rejection
            b.errorbar(100.*p,y,xerr=196.*np.sqrt(p*(1.-p)/row.draws),fmt=m,ms=5.5,
                       c=color,lw=1.3,capsize=2.2,zorder=3)
    for ax,zero,title in [(a,1.,'a   Noise estimate for B with radial controls'),
                           (b,5.,'b   At least one false positive in four tests')]:
        ax.axvline(zero,lw=.95,color=GREY,ls='--')
        ax.set_title(title,loc='left',pad=11)
        ax.axhspan(-.38,.38,color=RUST,alpha=.06,lw=0)
        ax.spines['left'].set_visible(False)
        ax.tick_params(axis='y',length=0,pad=7)
        ax.set_ylim(-.53,3.54)
        ax.grid(axis='x',alpha=.14)
    a.set_yticks(x,['Known covariance','Region estimates','Ignore shared sky','Independent edges'])
    b.set_yticks([])
    a.set_xlim(.5,1.067)
    b.set_xlim(0.,27.5)
    a.set_xlabel('Mean estimated error / exact noise SD',labelpad=6)
    b.set_xlabel('Family rejection rate  [%]',labelpad=6)
    legend(f,style)
    save(f,'angular_pair_noise')


if __name__=='__main__':
    scores()
    locality()
    noise()
