"""Z92–93. Map response, changes with radio covariates and retained sample."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals

SKY=[('south','South · 843 MHz',TEAL,'o'),('north','North · 1400 MHz',RUST,'s')]


def survivors():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.118,right=.977,top=.877,hspace=.64,wspace=.50)
    flow=read('racs_survivor_flow')
    bins=read('racs_survivor_bins')
    data=read('racs_survivor_main')
    for h,(region,label,col,mark) in enumerate(SKY):
        x=flow[(flow.area==region)&(flow.code=='all')&(flow.band=='full')&(flow.bin>=0)]
        a.plot(x.mean_D,x.main/x.n*100.,mark+'-',c=col,lw=1.5,ms=5.)
        y=bins[(bins.area==region)&(bins.band=='all')&(bins.layer=='y4')]
        np.testing.assert_array_equal(x.main,y.n)
        b.plot(y.abs_D,y.value,mark+'-',c=col,lw=1.5,ms=5.)
    for ax,ylabel,title in [(a,'Paired survivors   [%]','a   Map eligibility falls with |D|'),
                            (b,'Paired y   [10⁻⁶]','b   Unadjusted mean at 2.1′')]:
        ax.set(xlabel='Absolute local log difference',ylabel=ylabel)
        ax.set_title(title,loc='left',pad=10)
    b.axhline(0.,color=GREY,lw=.8)
    for ax,layer,unit,title in [(c,'y4','10⁻⁶','c   Standard Compton y'),(d,'tsznull','μK','d   tSZ-deprojected temperature')]:
        ax.axvline(0.,color=GREY,lw=.9)
        for i,r in enumerate([1.2,2.1,2.4]):
            for j,(region,label,col,mark) in enumerate(SKY):
                row=lookup(data,area=region,term='size',case='main',slot='pair',layer=layer,radius=r)
                intervals(ax,row,col,2.-i+.145-.29*j,1.,mark)
        style(ax,['1.2′','2.1′','2.4′'],title,'Slope per 0.10 in |U|   ['+unit+']')
    legend(fig,[(z[0].title(),*z[2:]) for z in SKY])
    save(fig,'racs_survivor')


def spectra():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.141,right=.968,top=.879,hspace=.65,wspace=.61)
    spec=read('racs_survivor_spectrum_main')
    for ax in [a,b,c,d]:
        ax.axvline(0.,color=GREY,lw=.85)
    for ax,panel,keys in [
        (a,'a   Adding nuisance variables',dict(base='Base',shape='Shape',compact='Older flag',all='Older flux')),
        (b,'b   Increment for the same sources',dict(add_shape='Shape',add_flag='Older flag',
                                                    add_spectrum='Older flux',add_all='All terms'))]:
        for i,k in enumerate(keys):
            for j,(region,label,col,mark) in enumerate(SKY):
                t=lookup(spec,area=region,term=k,case='main',layer='y4',radius=2.1,slot='pair')
                intervals(ax,t,col,len(keys)-1-i+.15-.3*j,1.,mark)
        style(ax,list(keys.values()),panel,('Slope' if ax is a else 'Change')+' per 0.10   [10⁻⁶]')
    for j,key in enumerate(['H','A','B']):
        t=lookup(spec,area='both',older=key,term='add_spectrum',case='main',layer='y4',radius=2.1,slot='pair')
        intervals(c,t,BLUE,2-j)
    style(c,['843 / F','1400 / F','1400 / 843'],'c   Three proxies on 2,297 positions','Slope change per 0.10   [10⁻⁶]')
    for j,r in enumerate([1.2,2.1,2.4]):
        for i,(layer,col,mark) in enumerate([('y4',BLUE,'o'),('triple',GREY,'D')]):
            t=lookup(spec,area='north',term='reverse_full',case='main',layer=layer,radius=r,slot='pair')
            intervals(d,t,col,2-j+.15-.3*i,1.,mark)
    style(d,['1.2′','2.1′','2.4′'],'d   Northern spectral slope','y per index unit   [10⁻⁶]')
    d.set_ylim(-.5,3.)
    for label,col,mark in [('Standard',BLUE,'o'),('Triple',GREY,'D')]:
        d.plot([],[],mark,c=col,label=label)
    d.legend(loc='upper center',ncol=2,handletextpad=.2,columnspacing=.9,fontsize=8.3)
    legend(fig,[z[1:] for z in SKY])
    save(fig,'racs_survivor_spectrum')


if __name__=='__main__':
    survivors()
    spectra()
