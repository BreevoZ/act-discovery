"""Z72–73. Regional scatter, local controls, and transfer of the flux distribution."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas

AREAS=[('north','NVSS',TEAL),('south','SUMSS',RUST)]


def style(ax,names,title,xlabel):
    ax.set_yticks(np.arange(len(names))[::-1],names,fontsize=9.5)
    ax.tick_params(axis='y',length=0)
    ax.spines['left'].set_visible(False)
    ax.set(ylim=(-.49,len(names)-.51),xlabel=xlabel)
    ax.set_title(title,loc='left',pad=10)


def intervals(ax,z,color,i,scale=1.,mark='o'):
    ax.errorbar(z.value*scale,i,xerr=[[(z.value-z.low)*scale],[(z.high-z.value)*scale]],
          fmt=mark,ms=5.,color=color,capsize=2.,lw=1.5)


def scatter():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.132,right=.974,wspace=.49,hspace=.57)
    stats=read('radio_scatter_block')
    t=read('radio_scatter_test')
    for i,(area,name,col) in enumerate(AREAS):
        ax=[a,b][i]
        h=stats[(stats.area==area)&(stats.term=='gap_S0')]
        x=np.log(h.rms.values)/np.log(1.25)
        y=100.*h.outcome.values.copy()
        w=h.weight.values
        for k in h.row.unique():
            u=h.row.values==k
            x[u]-=np.average(x[u],weights=w[u])
            y[u]-=np.average(y[u],weights=w[u])
        x0=100.*np.expm1(x*np.log(1.25))
        fit=lookup(t,area=area,term='gap_S0')
        np.testing.assert_allclose(100.*fit.value,w@(x*y)/(w@(x*x)),atol=1.e-7)
        ax.axhline(0.,c=GREY,lw=.8)
        ax.axvline(0.,c=GREY,lw=.8)
        ax.scatter(x0,y,s=38.*w/w.max(),fc=col,alpha=.45,linewidths=0.)
        v=np.linspace(x.min(),x.max(),100)
        r=100.*np.expm1(v*np.log(1.25))
        ax.plot(r,100.*fit.value*v,color=col,lw=2.)
        ax.set_title('ab'[i]+'   '+name+' within declination rows',loc='left',pad=10)
        ax.set(xlabel='RMS relative to row   [%]',ylabel='Pass gap − row mean   [pp]')
    test=read('radio_dilation_offset_test')
    for ax,(area,name,col),prefix in zip([c,d],AREAS,'cd',strict=True):
        ax.axvline(0.,c=GREY,lw=.9)
        intervals(ax,lookup(t,area=area,term='gap_S0'),col,4,100.)
        for j,radius in enumerate([12.,24.]):
            intervals(ax,lookup(test,area=area,radius=radius,part='off'),BLUE,3-2*j,100.,'D')
            intervals(ax,lookup(test,area=area,radius=radius,part='difference'),col,2-2*j,100.)
        style(ax,['Source','At 12′','Less 12′','At 24′','Less 24′'],prefix+'   '+name+' mask comparison',
              'Slope per 25% RMS increase   [pp]')
    save(fig,'radio_scatter')


def dilation():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.136,right=.968,wspace=.49,hspace=.57)
    data=read('radio_dilation_cv_bins')
    coeff=read('radio_dilation_summary')
    tests=read('radio_dilation_cv_gain')
    for ax,area in [(a,'north'),(b,'south')]:
        ax.axhline(0.,lw=.85,c=GREY)
        for model,label,col,mk in [('main','Quadratic',RUST,'s'),('cubic','Cubic',TEAL,'o')]:
            h=data[(data.area==area)&(data.model==model)]
            flux=np.sqrt(h.left*h.right)
            ax.errorbar(flux,100.*h.error,yerr=196.*h.fixed_se,fmt=mk+'-',color=col,
                      lw=1.15,capsize=1.7,label=label,ms=4.)
        ax.set_xscale('log')
        v=[10,20,50,100,200,400]
        ax.set_xticks(v,[str(k) for k in v])
        ax.set(xlabel='Radio flux density   [mJy]',ylabel='Observed − expected   [pp]',
               ylim=(-11.,10.))
        ax.legend(loc='upper left',fontsize=8.6,ncol=2,columnspacing=.95,handlelength=1.3)
    a.set_title('a   NVSS on withheld sky',loc='left',pad=10)
    b.set_title('b   SUMSS on withheld sky',loc='left',pad=10)
    c.axvline(0.,lw=.8,c=GREY)
    c.axvline(1.,lw=.8,c=GREY,ls='--')
    keys=[('north','main'),('north','low'),('north','high'),('north','stable'),('south','main')]
    labels=['NVSS','10–200','20–500','Isolated','SUMSS']
    for j,(area,case) in enumerate(keys):
        y=lookup(coeff,area=area,case=case)
        lo,hi=[float(x) for x in y.limits.split(' to ')]
        col=TEAL if area=='north' else RUST
        c.errorbar(y.beta,4-j,xerr=[[y.beta-lo],[hi-y.beta]],fmt='o',c=col,capsize=2.,lw=1.5,ms=5.)
    style(c,labels,'c   Equivalent flux shift','Exponent of local RMS')
    d.axvline(0.,lw=.8,c=GREY)
    pairs=[('main','main_base'),('cubic','cubic_base'),('cubic','main'),('curve','quartic')]
    for i,(p,t) in enumerate(pairs):
        for key,tag,col in AREAS:
            y=lookup(tests,area=key,model=p,reference=t)
            intervals(d,y,col,3-i+(.11 if key=='north' else -.11),1.,'o' if key=='north' else 's')
    style(d,['RMS, quad.','RMS, cubic','Cubic step','Interactions'],
          'd   Change in log score','Gain per 1,000 passes   [nats]')
    save(fig,'radio_dilation')


if __name__=='__main__':
    scatter()
    dilation()
