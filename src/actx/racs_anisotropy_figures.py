"""Z111. Shape slopes, Gaussian closure diagnostics and angle-dependent classification."""
from .microwave_center_figures import canvas
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,INK,lookup


def trends(ax,band,title):
    q=read('racs_anisotropy_main')
    g=read('racs_anisotropy_geometry')
    col=RUST if band=='flat' else BLUE
    cases=[('uncontrolled','Unadjusted'),('flux_cells','Flux and color'),
           ('additive','Linear controls'),('main','Primary'),('no20','Drop top 20'),
           ('closure','Add fit residual'),('invariant','Angle stable'),('both','Stable, valid axes')]
    ax.axvline(0.,c=GREY,lw=.9)
    ax.axhspan(3.52,4.48,fc='#eef3f6',ec='none',zorder=-2)
    for j,(case,_) in enumerate(cases):
        y=len(cases)-1-j
        if j<=3:
            row=lookup(q,area='act',band=band,flag=1,case=case,term='excess')
        else:
            row=lookup(g,area='act',band=band,case=case)
        ax.errorbar(row.value,y,xerr=[[row.value-row.low],[row.high-row.value]],
                    fmt='o' if j<4 else 's',ms=5.6,color=col,capsize=2.2,
                    mfc=col if j<=3 else 'white')
    ax.set_yticks(range(len(cases))[::-1],[v for k,v in cases],fontsize=9.)
    ax.set_title(title,loc='left',pad=8)
    ax.set(xlim=(-18.,7.) if band=='flat' else (-2.,.52),ylim=(-.65,7.65),
           xlabel='ACT excess change   [pp per 0.02 in χ]')
    ax.tick_params(axis='y',length=0)
    ax.spines['left'].set_visible(False)


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.159,wspace=.69,right=.97,hspace=.54)
    trends(a,'flat','a   Flat spectra')
    trends(b,'steep','b   Steep spectra')
    z=read('racs_anisotropy_rotation')
    for j,(band,col) in enumerate([('flat',RUST),('steep',BLUE)]):
        for i,code in enumerate(['S','M']):
            k=2*j+i
            rec=lookup(z,area='act',sample='all',structure=code,flag=1,band=band)
            c.plot([rec.median_abs*100.,rec.p95_abs*100.],[3-k]*2,c=col,lw=1.5)
            c.plot(rec.median_abs*100.,3-k,'o',c=col,ms=5.7,label='Median' if not k else None)
            c.plot(rec.p95_abs*100.,3-k,'s',mfc='white',mec=col,ms=5.7,label='95th' if not k else None)
            rec=lookup(z,area='act',sample='positive',structure=code,flag=1,band=band)
            for f,v in enumerate([100.*rec.ambiguous/rec.n,100.*rec.change_rate]):
                d.barh(3-k,v,height=.57,color='#cddbe1' if not f else col,
                       label=['Possible','Expected'][f] if not k else None)
                if f:
                    d.text(v+.25,3-k,f'{v:.1f}',va='center',fontsize=8.7,color=INK)
    for ax in [c,d]:
        ax.set_yticks([3,2,1,0],['Flat   S','Flat   M','Steep   S','Steep   M'],fontsize=9.)
        ax.tick_params(axis='y',length=0)
        ax.spines['left'].set_visible(False)
        ax.set_ylim(-.55,4.1)
    c.set_title('c   Departure from Gaussian area',loc='left',pad=8)
    c.set(xlabel='100 × |ln(R / Rg)|',xlim=(-.09,5.45))
    d.set_title('d   Classification changes on rotation',loc='left',pad=8)
    d.set(xlabel='Share of nonnegative fits   [%]',xlim=(0.,15.))
    for ax in [c,d]:
        ax.legend(loc='upper center',fontsize=9.2,ncol=2,columnspacing=1.3,handletextpad=.55)
    save(fig,'racs_anisotropy')


if __name__=='__main__':
    run()
