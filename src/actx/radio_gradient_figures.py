"""Z76–78. Separate broad gradients, phase scans and held-out odd tests."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas
from .radio_scatter_figures import intervals,style


def frame():
    fig,axes=canvas()
    fig.subplots_adjust(left=.133,right=.97,wspace=.48,hspace=.58)
    return fig,axes


def profile(ax,t,terms,title,ylabel):
    for decl in [-38,-34]:
        ax.axvline(decl,c=GREY,ls='--',lw=.9)
    for key,label,col,mk in terms:
        v=t[(t.term==key)&(t.case=='original')].sort_values('center')
        if len(v)!=20 or v.n.sum()!=9760:
            raise ValueError('profile')
        ax.errorbar(v.center,v.value,yerr=v.se,fmt=mk+'-',c=col,lw=1.15,
                    capsize=1.65,label=label,ms=4.2)
    ax.set(xlabel='Declination   [deg]',xlim=(-40.,-30.),ylabel=ylabel)
    ax.set_title(title,loc='left',pad=10)
    if len(terms)>1:
        ax.legend(loc='upper left',fontsize=8.8)


def envelope(d):
    if len(d)!=7 or d.value.std()>1.e-8:
        raise ValueError('missing spatial grids')
    v=d.iloc[0].copy()
    v.low=d.low.min()
    v.high=d.high.max()
    return v


def gradient():
    fig,(a,b,c,d)=frame()
    v=read('radio_gradient_curve')
    profile(a,v,[('peak','Peak proxy',RUST,'s'),('alpha','Index α',TEAL,'o')],
              'a   Paired components at 30–300 mJy','Mean spectral proxy')
    profile(b,v,[('size','Total / peak',BLUE,'o')],'b   Contribution from 843 MHz',
              'Mean log ratio in index units')
    c.axvline(0.,lw=.85,c=GREY)
    q=read('radio_gradient_test')
    for j,tag in enumerate(['outside','inside','high','lower']):
        value=lookup(q,side=tag,case='main',term='alpha')
        intervals(c,value,TEAL if j==0 else BLUE,3-j)
    style(c,['Exterior','Inside','Both','Lower |b|'],'c   Balanced strip difference',
          'North − south in α')
    t=read('radio_mosaic_step')
    s=t[(t.area=='overlap')&(t.case=='main')&(t.half==1.5)]
    d.axvline(0.,lw=.85,c=GREY)
    d.axhline(2.5,lw=.55,c=GREY,alpha=.5)
    for j,key in enumerate(['edge','placebo']):
        for i,term in enumerate(['alpha','peak','size']):
            h=envelope(s[(s.boundary==key)&(s.term==term)])
            intervals(d,h,[TEAL,RUST,BLUE][i],5-i-j*3,mark=['o','s','D'][i])
    style(d,['Edge α','Peak','Log ratio','Center α','Peak','Log ratio'],
             'd   Changes across mosaic rows','Mean local jump in index units')
    d.set_xticks([-.10,-.05,0.,.05])
    save(fig,'radio_gradient')


def scan(ax,tab,terms,title,ylabel,scale=1.):
    ax.axhline(0.,lw=.7,c=GREY)
    for x in [.25,.5,.75]:
        ax.axvline(x,lw=.75,c=GREY,linestyle='--')
    for term,area,label,col,ls in terms:
        z=tab[(tab.area==area)&(tab.term==term)&(tab.metric=='sphere')].sort_values('phase')
        np.testing.assert_allclose(z.phase,np.arange(48)/48.)
        x=np.r_[z.phase,1.]
        y=np.r_[z.value,z.value.iloc[0]]*scale
        ax.plot(x,y,ls,c=col,lw=1.7,label=label)
        ax.scatter(x[::12],y[::12],s=20.,color=col,zorder=3)
    ax.set(xlim=(-.02,1.02),xticks=np.arange(5)*.25,xlabel='RA shift / 3.75°',ylabel=ylabel)
    ax.set_title(title,loc='left',pad=10)
    ax.margins(y=.25)
    ax.legend(loc='upper center',ncol=3,fontsize=8.3,columnspacing=1.,handlelength=1.9,
            bbox_to_anchor=(.50,1.05))


def pointing():
    fig,(a,b,c,d)=frame()
    z=read('radio_pointing_phase')
    scan(a,z,[('alpha','overlap','Index α',TEAL,'-'),('peak','overlap','Peak',RUST,'--'),
              ('size','overlap','Ratio',BLUE,':')],'a   Apparent spectral slope',
         'Index units / deg²')
    for ax,key,title,label,k in [
          (b,'same','b   Equal total and peak numbers','Probability   [pp / deg²]',100.),
          (c,'noise','c   Excess peak uncertainty','mJy beam⁻¹ / deg²',1.)]:
        scan(ax,z,[(key,'overlap','Paired',TEAL,'-'),(key,'extension','Southern extension',RUST,'--')],
             title,label,k)
    tab=read('radio_pointing_main')
    d.axvline(0.,c=GREY,lw=.85)
    for i,case in enumerate(['main','compact','bright','alternate','local','fine','faint']):
        r=lookup(tab,case=case,area='overlap',metric='sphere',term='alpha')
        intervals(d,r,TEAL if i==0 else BLUE,6-i)
    style(d,['Main','Compact','≥70 mJy','843 MHz pos.','9° RA bins','0.25° bands','18–30 mJy'],
           'd   Index slope at zero shift','α / deg²')
    save(fig,'radio_pointing')


def partial(ax,t,h,key,title,ylabel):
    ax.axhline(0.,lw=.85,c=GREY)
    ax.axvline(0.,lw=.85,c=GREY)
    for sample,label,c,mk in [('discovery','30–300 mJy',TEAL,'o'),('faint','18–30 mJy',RUST,'s')]:
        z=t[(t['sample']==sample)&(t.term==key)]
        r=lookup(h,sample=sample,term=key,case='main')
        if len(z)!=10:
            raise ValueError('residual bins')
        ax.errorbar(z.x,z.value,yerr=z.se,fmt=mk,c=c,ms=4.7,capsize=1.9,lw=1.15,label=label)
        x=np.linspace(-.665,.665)
        ax.plot(x,r.value*x,c=c,lw=1.25)
    ax.set(xlabel='Residual Q   [deg²]',ylabel=ylabel)
    ax.set_title(title,loc='left',pad=10)


def parity():
    fig,(a,b,c,d)=frame()
    t=read('radio_parity_bins')
    z=read('radio_parity_main')
    partial(a,t,z,'alpha','a   Radio spectrum','Residual α')
    partial(b,t,z,'west','b   Relative position','Residual west offset   [arcsec]')
    a.legend(loc='upper left',fontsize=8.7)
    c.axvline(0.,lw=.85,c=GREY)
    c.axhline(2.5,lw=.55,c=GREY,alpha=.45)
    c.axhline(.5,lw=.55,c=GREY,alpha=.45)
    for j,sample in enumerate(['discovery','faint','lower','both']):
        for term,col,mk,off in [('alpha',TEAL,'o',.15),('peak',RUST,'s',-.15)]:
            r=lookup(z,sample=sample,case='main',term=term)
            intervals(c,r,col,3-j+off,mark=mk)
    style(c,['Discovery','A · faint','B · lower |b|','Both cuts'],
         'c   Two replication samples','α (circle) or peak (square) / deg²')
    d.axhline(0.,c=GREY,lw=.75)
    rows=read('radio_parity_rows')
    for key,col,mk,off in [('discovery',TEAL,'o',-.09),('faint',RUST,'s',.09)]:
        h=rows[(rows['sample']==key)&(rows.term=='alpha')&(rows.cut=='only')]
        np.testing.assert_equal(h.row.values,np.arange(8,17))
        d.errorbar(h.row+off,h.value,yerr=h.se,c=col,fmt=mk,ms=4.6,capsize=1.7,lw=1.15)
    d.set(xlabel='Nearest pointing row',xticks=np.arange(8,17),ylabel='α / deg²')
    d.set_title('d   Fit each row separately',loc='left',pad=10)
    save(fig,'radio_parity')


if __name__=='__main__':
    gradient()
    pointing()
    parity()
