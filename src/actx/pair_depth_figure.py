"""Z16e. Compare fixed depth and weighting rules across the two footprints."""
import numpy as np
import matplotlib.pyplot as plt
from .projection_figures import read,lookup,plot,styling,save,BLUE,RUST,TEAL,GREY,legend


def run():
    act=read('pair_depth_values')
    north=read('north_leverage_cuts').rename(columns={'estimate':'value'})
    north['df']=north.n-1
    fig,(x,y)=plt.subplots(1,2,figsize=(11.35,5.65),sharey=True)
    fig.subplots_adjust(left=.168,right=.985,top=.805,bottom=.16,wspace=.12)
    styles=[('North   0.75–1.10',RUST,'D'),('ACT   0.75–1.10',BLUE,'o'),('ACT   0.40–0.70',TEAL,'s')]
    legend(fig,styles,.99)
    labels=['All cells','Deep cells','Other cells','Exposure cap','Density weights']
    ticks=np.array([5.8,4.2,2.9,1.3,0.])
    for y0,kind in zip(ticks,['all','deep','other','cap90','density']):
        key={'deep':'deep_only','other':'outside_deep'}.get(kind,kind)
        row=lookup(north,band='near',sample=key)
        plot(x,row,y0+.29,RUST,'D')
        for j,(tag,(_,c,marker)) in enumerate(zip(['high','low'],styles[1:])):
            args=dict(sample=kind,tag=tag,band='near')
            plot(x,lookup(act,**args,quantity='res_sign'),y0-.29*j,c,marker)
            plot(y,lookup(act,**args,quantity='res_pressure'),y0+.18-.36*j,c,marker,1.e3)
    for ax in (x,y):
        ax.axhspan(2.18,4.95,color=GREY,alpha=.072,lw=0.)
    styling(x,ticks,labels,'Centered sign residual × 100','a   Spectroscopic agreement')
    styling(y,ticks,labels,r'Marked residual  [$10^{-9}$ in Compton $y$]','b   ACT + Planck pressure, 2.1′')
    x.set_xlim(-4.35,8.5)
    x.set_xticks([-4,-2,0,2,4,6,8])
    y.set_xlim(-43,71)
    save(fig,'pair_depth')


if __name__=='__main__':
    run()
