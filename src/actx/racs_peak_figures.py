"""Z112. Held-out gains at common nominal resolution and checks on K."""
import numpy as np
from .microwave_center_figures import canvas
from .completeness_figures import read,save,lookup,TEAL,BLUE,RUST,GREY,INK

MODELS=[('Totals + K','color',TEAL,'o'),('Peaks','peak',RUST,'s')]
AREAS=[('ACT north','north',BLUE,'o'),('ACT south','south',RUST,'D')]
X='Log loss decrease   [10⁻³ nat per source]'


def point(ax,y,row,c,mark,label):
    if not row.low<=row.value<=row.high:
        raise ValueError('estimate outside interval')
    err=np.array([[row.value-row.low],[row.high-row.value]])
    ax.errorbar(row.value,y,xerr=err,fmt=mark,c=c,label=label,ms=5,elinewidth=1.45,capsize=2.3)


def finish(ax,tags,title):
    n=len(tags)
    ax.axvline(0.,ymax=.88,color=GREY,lw=.9,zorder=-2)
    ax.set(xlabel=X,xlim=(-2.5,9.),ylim=(-.53,n+.47))
    ax.set_yticks(np.arange(n)[::-1],tags,fontsize=9.4)
    ax.tick_params(axis='y',length=0)
    ax.spines['left'].set_visible(False)
    ax.set_title(title,loc='left',pad=9)
    ax.legend(loc='upper center',ncol=2,fontsize=9.4,borderaxespad=.15,columnspacing=1.3,
              handletextpad=.4)


def entry(t,area,case,model='color',base='total'):
    return lookup(t,area=area,case=case,band='all',score='log',model=model,base=base)


def run():
    t,q,w,f=[read('racs_peak_'+k) for k in ['main','checks_main','subsets_main','fold']]
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.13,wspace=.58,hspace=.53,right=.97)
    for j,(tag,model,col,m) in enumerate(MODELS):
        for i,area in enumerate(['north','south','spt','at20']):
            r=entry(t,area,'main',model) if i<2 else entry(q,area,'external',model)
            point(a,3-i+.15-.3*j,r,col,m,tag if i==0 else None)
        for i,area in enumerate(['north','south']):
            s=f[(f.band=='all')&(f.area==area)&(f.fold>=0)]
            def column(model):
                g=s[s.model==model].sort_values('fold')
                np.testing.assert_array_equal(g.fold,np.arange(5))
                return g
            base,other=column('total'),column(model)
            np.testing.assert_array_equal(base.n,other.n)
            gain=(base.log.values-other.log.values)*1000
            np.testing.assert_allclose(np.average(gain,weights=base.n),
                                       entry(t,area,'main',model).value,atol=1e-6)
            b.bar(np.arange(5)+6*i-.196+.392*j,gain,.37,color=col,label=tag if i==0 else None)
    finish(a,['ACT north','ACT south','SPT-SZ','AT20G'],'a   Compared with integrated fluxes')
    b.axhline(0.,color=GREY,lw=.9)
    b.axvline(5.,color=GREY,lw=.8,ls=':')
    b.set(ylabel='Loss decrease   [10⁻³ nat per source]',ylim=(-1.,10.3),xlim=(-.75,10.75),
          xlabel='Held-out fold within ACT region')
    b.set_xticks([0,1,2,3,4,6,7,8,9,10],list('01234')*2)
    for x,tag in [(2.,'North'),(8.,'South')]:
        b.text(x,9.1,tag,ha='center',c=INK,fontsize=9.7)
    b.set_title('b   Fold variation',loc='left',pad=9)
    rows=[
        (c,'c   Changing the baseline or holdout',[
            ('Main',t,'main'),('72° holdout',q,'contiguous'),('Flexible',q,'flex'),
            ('Mean size',t,'both'),('Epoch change',q,'epochs'),('+ low2 size',q,'width')]),
        (d,'d   Changing the sample or label',[
            ('Narrow low1',w,'narrow'),('Clean mid',w,'clean_mid'),('S/N ≥ 80',w,'high_snr'),
            ('No SPT / AT20G',w,'not_other'),('20″ radius',w,'match20'),
            ('60″ radius',w,'match60'),('Displaced',w,'displaced')])]
    for ax,title,checks in rows:
        for j,(tag,area,col,m) in enumerate(AREAS):
            for i,(_,tab,case) in enumerate(checks):
                r=entry(tab,area,'main','both','mean') if case=='both' else entry(tab,area,case)
                point(ax,len(checks)-1-i+.15-.3*j,r,col,m,tag if i==0 else None)
        finish(ax,[h[0] for h in checks],title)
    save(fig,'racs_peak')


if __name__=='__main__':
    run()
