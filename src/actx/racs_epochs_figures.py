"""Z85–86. Public-mask and older millimeter-source associations."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals

BANDS=[('main','40–300',TEAL,'o'),('faint','20–40',RUST,'s')]
GROUPS=[('S','south'),('S','north'),('M','south'),('M','north')]


def curve(ax,points,spt,title):
    ax.axvline(0.,c=GREY,lw=.9,alpha=.8)
    for band,label,col,marker in BANDS:
        z=points[points.band==band].copy()
        z['n']=z['count'] if spt else z.n
        z['sum_p']=z.sync if spt else z.n*z.site_on
        z['sum_x']=z['mean']*z.n
        t=z.groupby('bin')[['n','sum_x','sum_p']].sum()
        x=t.sum_x/t.n
        rate=t.sum_p/t.n
        # Descriptive binomial score intervals, with no allowance for sky correlations.
        a=1.96**2/t.n
        center=(rate+.5*a)/(1.+a)
        half=np.sqrt(a*rate*(1.-rate)+.25*a*a)/(1.+a)
        lo=np.maximum(rate-center+half,0.)
        hi=np.maximum(center+half-rate,0.)
        ax.errorbar(x,100.*rate,yerr=np.array([lo,hi])*100.,c=col,fmt=marker+'-',
             capsize=1.8,ms=4.,lw=1.25,label=label+' mJy')
    ax.legend(fontsize=8.1,loc='upper center',handlelength=1.25)
    ax.set(ylim=(-3.,103.),xlabel='Local log ratio D   [later / earlier]',ylabel='Within 40″   [%]')
    ax.set_title(title,loc='left',pad=10)


def slopes(ax,tab,title,arm=False):
    ax.axvline(0.,c=GREY,lw=.85)
    for j,(code,area) in enumerate(GROUPS):
        for k,(band,label,col,mark) in enumerate(BANDS):
            row=lookup(tab,band='main' if arm else band,case='main',area=area,code=code,
                   term='site',slope=['down','up'][k] if arm else 'magnitude')
            intervals(ax,row,col,3-j+.155-.31*k,100.,mark)
    style(ax,[code+' · '+area for code,area in GROUPS],title,'Center excess per 0.10   [pp]')


def epochs():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.135,right=.971,hspace=.62,wspace=.51)
    points=read('racs_epochs_bins')
    tab=read('racs_epochs_main')
    curve(a,points,False,'a   ACT mask centers')
    slopes(b,tab,'b   Absolute difference after adjustment')
    slopes(c,tab,'c   Brighter group by direction',True)
    c.set_ylim(-.52,4.15)
    for (_,label,col,mark),name in zip(BANDS,['Faded','Brightened'],strict=True):
        c.plot([],[],ls='none',color=col,marker=mark,label=name)
    c.legend(loc='upper center',ncol=2,fontsize=8.4,columnspacing=.7,handletextpad=.2)
    w=read('racs_epochs_checks_tail')
    d.axvline(0.,c=GREY,lw=.85)
    for j,(code,area) in enumerate(GROUPS):
        t=lookup(w,code=code,area=area,term='site_on')
        intervals(d,t,BLUE,3-j,100.,'D')
    style(d,[code+' · '+area for code,area in GROUPS],'d   Same field and brightness bin',
              'High − low disagreement   [pp]')
    save(fig,'racs_epochs')


def effects(ax,tab,name,measures,title):
    ax.axvline(0.,color=GREY,lw=.85)
    for j,key in enumerate(measures):
        for k,(band,label,col,mark) in enumerate(BANDS):
            row=lookup(tab,case=name,band=band,term=key,slope='magnitude')
            intervals(ax,row,col,len(measures)-1-j+.145-.29*k,100.,mark)
    style(ax,list(measures.values()),title,'Excess per 0.10 in |D|   [pp]')


def spt():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.127,right=.976,hspace=.60,wspace=.58)
    curve(a,read('racs_spt_bins'),True,'a   Earlier SPT synchrotron sources')
    t=read('racs_spt_main')
    effects(b,t,'main',dict(sync='Sync',numeric='P < 0.5',pure='P < 0.1',high='≥6σ sync',dust='Dust'),
             'b   Classification and sensitivity')
    effects(c,t,'paired',dict(act='ACT',spt='SPT',joint='Both',act_alone='ACT only',spt_alone='SPT only'),
            'c   Overlapping positions')
    u=read('racs_spt_overlap')
    x=np.array([0.,1.])
    start=np.zeros(2)
    for key,col,label in [('joint',TEAL,'Both'),('act_alone',BLUE,'ACT only'),('spt_alone',RUST,'SPT only')]:
        n=np.array([lookup(u,case='paired',band=band)[key] for band,_,_,_ in BANDS])
        d.barh(x,n,left=start,color=col,height=.48,label=label)
        for j,nn in enumerate(n):
            if nn>=40:
                d.text(start[j]+nn/2.,x[j],str(int(nn)),color='white',ha='center',va='center',fontsize=9.7)
            else:
                d.text(start[j]+nn+5.,x[j],str(int(nn)),color=col,ha='left',va='center',fontsize=10.)
        start+=n
    d.set(yticks=[0.,1.],yticklabels=['40–300','20–40'],ylim=(1.6,-.85),xlim=(0.,346.),
         xlabel='Number of matched positions',ylabel='Radio flux   [mJy]')
    d.set_title('d   Matches at the source itself',loc='left',pad=10)
    d.legend(loc='upper center',ncol=3,columnspacing=.8,fontsize=8.4,handlelength=1.3)
    save(fig,'racs_spt')


if __name__=='__main__':
    epochs()
    spt()
