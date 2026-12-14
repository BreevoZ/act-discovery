"""Z94–95. Equal-count exclusion, conditioning on radio brightness, and predictive error."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,legend
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals

AREAS=[('south','South',TEAL,'o'),('north','North',RUST,'s')]


def rank():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.145,right=.977,top=.879,hspace=.67,wspace=.58)
    v=read('racs_survivor_score_main')
    u=read('racs_survivor_score_risk')
    for ax in (a,b):
        ax.axvline(0.,color=GREY,lw=.85)
    for i,(area,name,color,mark) in enumerate(AREAS):
        for j,frac in enumerate([5,10,20]):
            for ax,ref in [(a,'unfiltered'),(b,'F')]:
                r=lookup(v,area=area,case='main',fraction=frac,rule='full',reference=ref,
                         layer='y4',radius=2.1,slot='pair')
                intervals(ax,r,color,2-j+.15-.30*i,1.,mark)
        for j,k in enumerate(['F','prior','full']):
            row=lookup(u,area=area,case='main',fraction=10,rule=k)
            pos=2-j+.15-.30*i
            c.plot(row.removed_F,pos,mark,c=color,ms=5)
            d.plot(row.removed_D,pos,mark,c=color,ms=5)
    b.set_xticks(np.arange(-.05,.151,.05))
    labels=['5%','10%','20%']
    style(a,labels,'a   Score cut vs keeping all','Shift of retained mean y   [10⁻⁶]')
    style(b,labels,'b   Score cut vs flux cut','Difference of retained means   [10⁻⁶]')
    methods=['Flux','No change term','Full score']
    style(c,methods,'c   Sources dropped at 10%','Mean flux at 887.5 MHz   [mJy]')
    style(d,methods,'d   Sources dropped at 10%','Mean absolute log difference')
    c.set_xlim(0.,155.)
    d.set_xlim(0.,.125)
    legend(fig,[u[1:] for u in AREAS])
    save(fig,'racs_survivor_score')


def colors():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.138,right=.974,top=.876,hspace=.66,wspace=.59)
    v=read('racs_survivor_pivot_main')
    risk=read('racs_survivor_predict_risk')
    totals=read('racs_survivor_predict_main')
    for ax in [a,b,d]:
        ax.axvline(0.,color=GREY,lw=.85)
    freq=[('low','Lower frequency',TEAL,'o'),('high','1400 MHz',RUST,'s')]
    for j,(setting,desc,col,mark) in enumerate(freq):
        for i,tag in enumerate(['north','both','legacy','extension']):
            r=lookup(v,sample=tag,case='main',slot='pair',layer='y4',radius=2.1,pivot=setting)
            intervals(a,r,col,3-i+.14-.28*j,1.,mark)
        for i,k in enumerate(['on','ref','pair']):
            r=lookup(v,sample='north',case='main',slot=k,layer='y4',radius=2.1,pivot=setting)
            intervals(b,r,col,2-i+.14-.28*j,1.,mark)
        for i,k in enumerate(['main','linear','contiguous','clear10']):
            r=lookup(totals,sample='north',case=k,slot='pair',layer='y4',
                     radius=2.1,model='both',reference=setting)
            intervals(d,r,col,3-i+.14-.28*j,1.,mark)
        for i in range(5):
            q=lookup(risk,sample='north',case='main',model=setting,fold=i)
            r=lookup(risk,sample='north',case='main',model='both',fold=i)
            c.plot(i+1-.09+.18*j,100.*(1.-r.mse/q.mse),mark,c=col,ms=5)
    style(a,['All','Overlap','Older pair','Extension'],'a   Fix each brightness in turn','y per index unit   [10⁻⁶]')
    style(b,['Source','Reference','Difference'],'b   Where is the color dependence?','y per index unit   [10⁻⁶]')
    c.set(xlim=(.5,5.5),xticks=np.arange(1,6),ylim=(0.,4.6),xlabel='Held-out fold',ylabel='MSE reduction   [%]')
    c.set_title('c   Two bands vs one',loc='left',pad=10)
    style(d,['Primary','Linear','Contiguous','10′ clear'],'d   Effect of refitting by direction','MSE reduction   [10⁻¹²]')
    legend(fig,[z[1:] for z in freq])
    save(fig,'racs_survivor_pivot')


if __name__=='__main__':
    rank()
    colors()
