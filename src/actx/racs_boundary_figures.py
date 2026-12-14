"""Z100. Selection rates, local jumps and improvements on withheld sky."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals
from . import racs_boundary_radio as e


def boundary():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.106,right=.969,wspace=.58,hspace=.66)
    p,ok=e.model()
    if not ok:
        raise ValueError('figure requires a validated margin')
    v=read('racs_boundary_main')
    z=read('racs_boundary_bins')
    x=e.b.r2.collect()
    data=e.b.matched()
    keep=~x.id.isin(data['p_id'][e.b.pool(data)])
    import pandas as pd
    unused=keep&(pd.factorize(x.field_id,sort=True)[0]%5==0)&(x.flag!=2)
    h=x[unused]
    sn,ratio,margin=e.measure(h,p)
    for flag,color in [(0,TEAL),(1,RUST)]:
        mask=h.flag.values==flag
        a.scatter(sn[mask],ratio[mask],s=1.,color=color,alpha=.22,edgecolors='none',rasterized=True)
    snr=np.geomspace(12.,1000.,220)
    a.plot(snr,e.envelope(snr,p),color='#1a3040',lw=1.5)
    a.set(xscale='log',xlim=(12.,1000.),ylim=(.98,1.25),xlabel='Peak / noise',ylabel='Total / peak')
    a.set_xticks([15,30,60,120,250,500,1000],['15','30','60','120','250','500','1000'])
    a.minorticks_off()
    a.set_title('a   Withheld radio fields',loc='left',pad=10)
    a.text(.96,.93,'Flag 1',color=RUST,ha='right',va='top',weight='bold',transform=a.transAxes)
    a.text(.05,.07,'Flag 0',color=TEAL,va='bottom',weight='bold',transform=a.transAxes)
    bands=[('flat','Flat',RUST,'s'),('steep','Steep',TEAL,'o')]
    for j,(band,lab,color,mark) in enumerate(bands):
        sub=z[(z.band==band)&(z.n>=10)]
        b.scatter(sub.margin,sub.excess,s=12.+55.*np.sqrt(sub.n/sub.n.max()),c=color,
                  marker=mark,label=lab,linewidths=0.)
        for k,w in enumerate([.0125,.02,.03,.04,.06,.08]):
            q=lookup(v,band=band,case='main',kind='local',window=w,term='step',outcome='site')
            intervals(d,q,color,5-k+.14-.28*j,1.,mark)
    b.axvline(0.,lw=.95,color=GREY)
    b.set(xlabel='Log distance from envelope',ylabel='Excess   [pp]')
    b.set_title('b   Raw center matches',loc='left',pad=10)
    b.legend(frameon=False,fontsize=9.)
    cases=[('main','All flat'),('raw','Raw ratio'),('clip','Clipped'),('center','Central 0.08'),
           ('first_size','First size'),('old','Older color'),('main','All steep')]
    for j,(key,_) in enumerate(cases):
        band='steep' if j==len(cases)-1 else 'flat'
        row=lookup(v,band=band,case=key,kind='slope',term='continuous',outcome='site')
        intervals(c,row,TEAL if band=='steep' else RUST,len(cases)-1-j,1.,'o' if band=='steep' else 's')
    style(c,[j[1] for j in cases],'c   Conditional trend','Excess per 0.05 log unit   [pp]')
    style(d,['0.0125','0.02','0.03','0.04','0.06','0.08'],'d   Jump by half-width','Boundary contrast   [pp]')
    for ax in [c,d]:
        ax.axvline(0.,color=GREY,lw=.9)
    save(fig,'racs_boundary')


def forecast():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.162,right=.973,top=.868,wspace=.625,hspace=.64)
    risk=read('racs_boundary_forecast_fold')
    v=read('racs_boundary_forecast_main')
    models=[('flag','Flag only',TEAL,'s'),('size','Continuous',RUST,'o')]
    for j,(model,label,col,mark) in enumerate(models):
        for g in range(5):
            tag=dict(case='main',band='flat',fold=g)
            y=lookup(risk,**tag,model=model)
            z=lookup(risk,**tag,model='base')
            a.scatter(1000.*(z.log-y.log),4-g+.117-.234*j,color=col,marker=mark,s=30)
        for h,case in enumerate(['main','contiguous','flex','linear']):
            for ax,rule in [(b,'log'),(c,'brier')]:
                row=lookup(v,case=case,rule=rule,model=model,base='base',band='flat')
                intervals(ax,row,col,3-h+.13-.26*j,1.,mark)
    comps=[('size','flag','Size vs flag'),('both','flag','Add size'),('both','size','Add flag')]
    for k,(model,base,_) in enumerate(comps):
        row=lookup(v,case='main',band='flat',model=model,base=base,rule='log')
        intervals(d,row,BLUE,2-k)
    for ax in [a,b,c,d]:
        ax.axvline(0.,color=GREY,lw=.85)
    labels=['Main','Contiguous','Flexible','Linear size']
    style(a,['Fold '+str(j+1) for j in range(5)],'a   Flat spectra by fold','Log gain   [10⁻³ nat]')
    style(b,labels,'b   Log score','Log gain   [10⁻³ nat]')
    style(c,labels,'c   Brier score','Brier gain   [10⁻³]')
    style(d,[j[2] for j in comps],'d   Incremental value','Log gain   [10⁻³ nat]')
    legend(fig,[j[1:] for j in models])
    save(fig,'racs_boundary_forecast')


if __name__=='__main__':
    boundary()
    forecast()
