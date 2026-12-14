"""Z114. Analytic limits, discrete spectral hull and nonlinear noise trials."""
import numpy as np
from matplotlib.ticker import NullFormatter
from . import racs_gaussian_envelope as e
from .microwave_center_figures import canvas
from .completeness_figures import read,lookup,save,TEAL,RUST,INK,BLUE,GREY
from .figures import AMBER


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.095,right=.965,wspace=.32,hspace=.5)
    t=read('racs_gaussian_proportional')
    s=read('racs_gaussian_sampling')
    u=read('racs_gaussian_hull')
    q=read('racs_gaussian_refits')
    extra=read('racs_gaussian_retry').iloc[0]
    a.axhline(1.,c=GREY,lw=.85,ls=':')
    a.axhline(e.a.BOUND,c=GREY,lw=.85,ls='--')
    a.semilogx(t.b,t.weight,c=TEAL,lw=2.,label='Continuum')
    for tag,name,col,m in [('fine','Fine pixels',BLUE,'o'),('short','Small window',RUST,'s'),
                           ('coarse','Coarse pixels',AMBER,'D')]:
        r=s[(s['case']==tag)&(s['shape']=='circle')]
        a.plot(r.b,r.weight,linestyle='none',marker=m,mfc='white',mec=col,mew=1.2,ms=8 if tag=='fine' else 5,label=name)
    a.text(.062,1.127,'Limit 1.10355',fontsize=9.3,c=GREY)
    a.set(xlim=(.05,100.),ylim=(.45,1.43),xlabel='Noise / image variance scale   $b$',
          ylabel='Optimal peak weight')
    a.legend(loc='lower right',fontsize=8.9,handletextpad=.45)
    b.axhline(0,c=GREY,lw=.85)
    x=np.linspace(0.,16.,3001)
    lo,hi=e.envelope(x)
    b.fill_between(x,lo,hi,color=BLUE,alpha=.10)
    b.plot(x,hi,color=TEAL,label='Upper limit')
    b.plot(x,lo,color=RUST,label='Lower limit')
    for i,y in enumerate([u.polygon_lo,u.polygon_hi]):
        b.plot(u.v[::9],y[::9],ls='none',marker='.',ms=4.5,c=INK,label='Discrete hull' if not i else None)
    b.scatter([e.V0],[e.H0],s=37,c=RUST,zorder=4)
    ring=e.line(.37)
    b.plot(*ring,marker='*',c=INK,ms=11)
    b.annotate('Ring',xy=ring,xytext=(3.2,.48),fontsize=9,
               arrowprops=dict(arrowstyle='-',color=INK,lw=.8))
    b.set(xlim=(-.4,16.4),ylim=(-2.85,1.62),xlabel='Ratio variance   $v$',ylabel='Peak–ratio covariance   $h$')
    b.legend(loc='upper right',fontsize=8.4,handlelength=1.5)
    w=np.linspace(1.,3.5,501)
    y=np.sqrt([e.ceiling(j) for j in w])
    c.fill_between(w,y,color=BLUE,alpha=.10)
    c.plot(w,y,color=BLUE,lw=2.)
    r=lookup(read('racs_gaussian_ceiling').round(5),weight=1.85938)
    c.plot([1.,r.weight,r.weight],[r.rms,r.rms,0.],c=GREY,ls='--',lw=.9)
    c.plot(r.weight,r.rms,'o',ms=5,c=RUST)
    c.annotate('RMS limit ≈ 1.073 at 1.86',xy=(r.weight,r.rms),xytext=(1.89,2.44),
               arrowprops=dict(arrowstyle='-',color=RUST),color=RUST,fontsize=9.4)
    c.text(1.15,.46,'Allowed',fontsize=9.5,c=BLUE)
    c.set(xlim=(1.,3.5),ylim=(0.,4.11),xlabel='Optimal peak weight',ylabel='Normalized RMS of log ratio')
    for i,(case,name,col,m) in enumerate([('beam','Matched',TEAL,'o'),('large','At limit',BLUE,'s'),
            ('crossed','Rotated',GREY,'D'),('annulus','Ring',RUST,'^'),('hybrid','Mixture',AMBER,'v')]):
        g=q[(q['case']==case)&(q.snr>0)].sort_values('snr')
        v=g.delta_weight.values.copy()
        if case=='large':
            v[0]=extra.weight-lookup(q,case='large',snr=0).weight
        d.loglog(g.snr,abs(v),color=col,marker=m,lw=1.25,ms=5,label=name)
    d.set_xticks([25,100,400],['25','100','400'])
    d.xaxis.set_minor_formatter(NullFormatter())
    d.set(xlim=(20.,490.),ylim=(5.e-6,.11),xlabel='Peak signal to noise',
          ylabel='Absolute nonlinear shift in weight')
    d.legend(loc='lower left',fontsize=8.4,borderaxespad=.3,ncol=1,handletextpad=.5)
    for ax,title in zip([a,b,c,d],['a   Gaussian covariance, proportional axes',
           'b   All stationary spectra in the continuum','c   Variance ceiling above unit weight',
           'd   Paired image refits'],strict=True):
        ax.set_title(title,loc='left',pad=10)
    save(fig,'racs_gaussian')


if __name__=='__main__':
    run()
