"""Z105. Absolute offsets, the null directional contrast, and conditional sensitivity."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals


def run():
    v=read('racs_pair_geometry_main')
    w=read('racs_pair_offsets')
    r=read('racs_pair_sensitivity_power')
    u=read('racs_pair_sensitivity_axes')
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.15,right=.96,top=.922,wspace=.57,hspace=.62,bottom=.084)
    sel=w[(w.resolved==1)&w.compact]
    if len(sel)!=200:
        raise ValueError('main objects')
    for x,lab,col in [('z_mid','Raw',GREY),('b','Calibrated',TEAL)]:
        rad=np.hypot(sel[x+'_east'],sel[x+'_north'])
        a.step(np.r_[0.,np.sort(rad)],np.arange(len(rad)+1)/len(rad),where='post',color=col,label=lab)
    a.legend(loc='lower right',borderpad=.4)
    a.set(xlabel='Mid to low1 displacement   [arcsec]',ylabel='Cumulative fraction',ylim=(0,1.035),xlim=(0,3.25))
    a.set_title('a   Position calibration',loc='left',pad=10)
    b.axvline(0.,color=GREY,lw=.8)
    labs=[]
    for j,(lab,key,case) in enumerate([
            ('Along','along','main'),('Across','across','main'),('Difference','q','main'),
            ('Rotated 45°','q45','main'),('Other pairing','q','other'),('25 neighbors','q','c25'),
            ('100 neighbors','q','c100'),('Low1 tile','q','ctile')]):
        row=lookup(v,case=case,sample='flag1',term=key)
        intervals(b,row,TEAL if row.primary else BLUE,7-j)
        labs.append(lab)
    style(b,labs,'b   Alignment of offsets','Mean product   [arcsec²]')
    c.axvline(0.,color=GREY,lw=.8)
    for j,(lab,group) in enumerate([('Flag 1','flag1'),('Flag 0','flag0')]):
        for k,num in enumerate([1,5,10,50]):
            row=lookup(u,sample=group,term='near'+str(num))
            col,mark=[(TEAL,'o'),(RUST,'s')][j]
            intervals(c,row,col,3-k+.14-.28*j,1.,mark)
        c.plot([],[],ls='none',marker=mark,c=col,label=lab)
    style(c,['1','5','10','50'],'c   Axis alignment with neighbors','Mean cosine of twice the angle difference')
    c.set_ylabel('Neighbors per target',labelpad=12)
    c.set_xlim(-.08,.53)
    c.legend(loc='center left',bbox_to_anchor=(.12,.5),borderpad=.3,handletextpad=.4,frameon=False)
    for count,sd,col,mark in [(200,0.,TEAL,'o'),(200,30.,BLUE,'s'),(200,60.,RUST,'^'),(10,0.,GREY,'d')]:
        q=r[(r.rotation=='region')&(r.fraction==.25)&(r.affected==count)&(r.axis_scatter==sd)]
        d.plot(q.separation,q.reject,c=col,marker=mark,ms=4.8,lw=1.5,label=f'{count} sources, {int(sd)}°')
    d.legend(loc='upper left',fontsize=8.7,handletextpad=.4,borderpad=.3)
    d.set(xlabel='Injected component separation   [arcsec]',ylabel='Fraction detected',ylim=(-.045,1.05))
    d.set_title('d   Injected displacement',loc='left',pad=10)
    save(fig,'racs_pair_geometry')


if __name__=='__main__':
    run()
