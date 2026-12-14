"""Z59. Selection changes, flux-dependent retention and bright-tail sensitivity."""
import numpy as np
from .completeness_figures import read,save,GREY,TEAL,RUST,BLUE,lookup
from .microwave_center_figures import canvas
from .registration_diagnostics import forest

STYLES=[('near','Near',TEAL,'o',-.09),('projected','Projected',RUST,'s',.09)]


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.148,wspace=.55,hspace=.54)
    checks=read('companion_retention_checks')
    items=[]
    for k,label in [('primary','Main'),('outside10','Outside 10′'),
            ('disjoint','Disjoint'),('inner','Inner match'),('empty2','Empty 2′')]:
        x=lookup(checks,test=k,stage='prior',outcome='count')
        items.append((label,x.delta,x.se,BLUE if k=='primary' else TEAL))
    forest(a,items,'a   Reciprocal matches within 10″','Near − projected per 10,000 galaxies',1.e4)
    a.set_xlim(-2.,51.)
    x=read('companion_retention_ratio')
    for k,name,col,marker,shift in STYLES:
        samples=[lookup(x,test=key,kind='survival',term='on') for key in ['galaxies','base','cap100','raw']]
        y,e=np.array([(q[k],q[k+'_se']) for q in samples]).T
        b.errorbar(np.arange(4)+shift,y*100.,yerr=196*e,c=col,marker=marker,label=name,ms=5.2,
                   elinewidth=1.5,ls='none',capsize=2)
    b.set(xticks=np.arange(4),xticklabels=['Galaxies','Matches','Capped','Full flux'],
          ylim=(42.,98.),xlim=(-.36,3.36),ylabel='Retained fraction   [%]')
    b.set_title('b   Surviving a clear 3.7′ aperture',loc='left',pad=10)
    b.legend(loc='lower left',fontsize=9.)
    for k,name,col,marker,shift in STYLES:
        z=[lookup(x,test='ge'+str(j),kind='survival',term='on') for j in (0,5,15,50,100,300)]
        y,e=np.array([(q[k],q[k+'_se']) for q in z]).T
        c.errorbar(np.arange(6)+shift,y*100.,yerr=196*e,c=col,marker=marker,label=name,
                   ms=5.,capsize=2,lw=1.3)
    c.set(xticks=np.arange(6),xticklabels=['<5','5–15','15–50','50–100','100–300','≥300'],
          ylim=(0.,100.),ylabel='Matches retained   [%]',xlabel='Integrated NVSS flux density   [mJy]')
    c.tick_params(axis='x',labelsize=8.7)
    c.set_title('c   A strong brightness dependence',loc='left',pad=10)
    c.legend(loc='lower left',fontsize=9.)
    drop=read('companion_retention_drop')
    d.axhline(0.,lw=.9,ls='--',color=GREY)
    for key,name,col,m in [('raw','Full flux',BLUE,'o'),('cap100','Capped',RUST,'s')]:
        q=drop[(drop.outcome==key)&(drop.order=='brightest')]
        d.plot(np.arange(len(q)),q.remainder*1.e3,marker=m,c=col,label=name,ms=4.8,lw=1.35)
    d.set(xticks=np.arange(len(q)),xticklabels=q.removed.to_numpy(),ylim=(-65.,5.),
          xlabel='Brightest components omitted',ylabel='Change in gap   [μJy / galaxy]')
    d.set_title('d   Influence on flux contrast',loc='left',pad=10)
    d.legend(fontsize=9.,loc='lower right')
    save(fig,'companion_retention')


if __name__=='__main__':
    run()
