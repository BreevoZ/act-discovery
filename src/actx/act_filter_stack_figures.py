"""Z123 and Z124. Angular response of signed stacks and the unbounded band result."""
import numpy as np
from .act_filter_figures import canvas,read,save,lookup,AREAS,BLUE,GREY,RUST,TEAL,INK
from . import act_filter_tail_bands as bands

KEYS=[('north','y4','North  y',BLUE,'-','o'),('south','y4','South  y',RUST,'-','D'),
      ('north','tsznull','North  T',TEAL,'--','s'),('south','tsznull','South  T',INK,'--','^')]


def subset(z,k):
    return z[(z.area==k[0])&(z.layer==k[1])]


def run():
    fig,(a,b,c,d)=canvas()
    fig.set_size_inches(11.75,7.95)
    fig.subplots_adjust(left=.105,right=.974,wspace=.415,hspace=.525)
    tab=read('act_filter_stack_window')
    signals=read('act_filter_stack_signal')
    shifts=read('act_filter_stack_removed')
    short=read('act_filter_tail_main')
    better=read('act_filter_tail_smooth')
    final=read('act_filter_tail_sharp')
    a.axhline(1.,ls=':',color=INK,lw=1.)
    z=subset(tab,KEYS[1])
    y=z[z.ell.between(32,180)]
    e=lookup(signals,area='south',layer='y4',mode='single',first=32)
    a.plot(y.ell,y.bound,lw=1.1,color=RUST,label='Full 5% penalty')
    a.plot(y.ell,y.V/y.A/e.lower**2,lw=1.05,color=TEAL,label='One-sided limit')
    a.set(xlim=(31.,182.),ylim=(.32,1.2),xlabel='Mark multipole',ylabel='Variance ratio bound')
    a.set_title('a   Single degrees in the south, standard y',loc='left',pad=10)
    a.legend(loc='upper right',fontsize=8.5)
    b.axvline(1.,ls=':',color=INK,lw=1.)
    for j,key in enumerate(KEYS):
        area,layer,name,color,ls,marker=key
        where=dict(area=area,layer=layer)
        z=subset(shifts,key)
        obs=lookup(signals,mode='single',first=32,**where)
        lo=z.nominal.min()
        hi=z.nominal.max()
        b.plot([lo,hi],[3-j]*2,lw=2.,color=color)
        b.plot([lo,hi],[3-j]*2,ls='none',marker='|',ms=8.,mew=1.2,color=color)
        b.plot(obs.max_sharp,3-j,marker=marker,ms=5.8,c=color)
        x=bands.powers(area,'y' if layer=='y4' else 'T')
        pre=bands.prefix(x)
        u=np.arange(32,len(x)//2+1)
        V=pre[2*u]-pre[u]
        ratio=V[:,1]/(bands.k.BASE*V[:,0])
        c.plot(u,ratio,c=color,ls=ls,lw=1.28,label=name)
        sharp=lookup(final,**where)
        smooth=lookup(better,**where)
        base=lookup(short,**where)
        d.plot([0,1,2,3],[base.white,sharp.ratio,smooth.smooth,base['tail']],
                c=color,lw=1.2,ls=ls,marker=marker,ms=4.5)
    b.set_yticks(np.arange(4)[::-1],[x[2] for x in KEYS])
    b.set(xlim=(.55,1.105),ylim=(-.45,3.43),xlabel='Peak ratio at the nominal sharp cutoff')
    b.spines['left'].set_visible(False)
    b.tick_params(axis='y',length=0)
    b.set_title('b   Sensitivity to removing one sky region',loc='left',pad=10)
    c.set(xscale='log',xlim=(32.,7168.),ylim=(.507,.745),xlabel='Lower edge of octave in multipole',
           ylabel='Variance ratio bound')
    c.set_xticks([32,100,300,1000,3000,7000],['32','100','300','1,000','3,000','7,000'])
    c.minorticks_off()
    c.set_title('c   Broad bands with moving edges',loc='left',pad=10)
    c.legend(loc='lower right',ncol=2,fontsize=8.8,columnspacing=1.)
    d.axhline(1.,ls=':',color=INK,lw=1.)
    d.set(ylim=(.59,1.035),xlim=(-.2,3.2),ylabel='Variance ratio bound')
    d.set_xticks([0,1,2,3],['Independent','All broad\nbands','Smoothed\ntail','Direct\ntail'])
    d.set_title('d   Worst case and two earlier bounds',loc='left',pad=10)
    save(fig,'act_filter_stack')


if __name__=='__main__':
    run()
