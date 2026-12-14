"""Z115. Compare synthetic weight and score summaries without tuning the cases."""
import numpy as np
import pandas as pd
from . import racs_noise_population as u
from .completeness_figures import read,lookup,save,TEAL,RUST,BLUE,GREY,INK
from .microwave_center_figures import canvas
from .figures import AMBER

CASES=['low25','cut25','high100','quiet','local','loud','selected','shifted','maximum',
       'ring','total_extra','broaden','coupled']
TAGS=['S/N 25','25 + cut','S/N 100','Low mid RMS','Local','High mid RMS',
      'Selected','Shifted','Max. Gaussian','Ring','Extra total','Broadened','Coupled']
HIGHLIGHT={'local':TEAL,'ring':BLUE,'coupled':RUST,'total_extra':AMBER}


def compare():
    m=read('racs_noise_cv')
    t=m[(m.labels=='draw')&(m.basis=='flex')]
    q=pd.concat([read('racs_noise_weights_'+str(i)) for i in range(8)])
    mix=t.merge(q,on=['case','rep','n'],validate='one_to_one')
    z=read('racs_noise_population')
    mix=mix.merge(z,on=['case','rep','n','events'],validate='one_to_one')
    if len(mix)!=u.NREPS*len(CASES) or set(mix.case)!=set(CASES):
        raise ValueError('incomplete trial')
    ref=read('racs_peak_main')
    terms=dict(area='north',case='main',score='log',band='all',base='total')
    k=lookup(ref,model='color',**terms).value
    peak=lookup(ref,model='peak',**terms).value
    w=lookup(read('racs_peak_transfer_fits'),job=-1,model='wide').low
    rows=[]
    for key in CASES:
        v=mix[mix.case==key]
        h=v.K_vs_TT>=k
        p=v.PP_vs_TT>=peak
        r=v.low>=w
        rows.append(dict(case=key,n=len(v),ref_k=k,ref_peak=peak,ref_weight=w,
            above_k=h.sum(),above_peak=p.sum(),above_low=r.sum(),
            k_and_low=(h&r).sum(),peak_and_low=(p&r).sum(),all_three=(h&p&r).sum(),
            mean_sd_k=v.sd_k.mean(),mean_sd1=v.sd1.mean(),mean_slope=v.slope_prob.mean(),
            se_slope=v.slope_prob.sem(),mean_change=v.gain_prob.mean(),se_change=v.gain_prob.sem(),
            energy_gain=v.improve_pp.mean(),mean_bias=v.mean1.mean()))
    return mix,k,w,rows


def forest(ax,tab,field,ref,lim,label,title):
    ax.axvline(ref,color=INK,ls='--',lw=1.05)
    if lim[0]<=0:
        ax.axvline(0.,color=GREY,lw=.8)
    for i,key in enumerate(CASES):
        v=tab.loc[tab.case==key,field]
        y=len(CASES)-1-i
        lo,mid,hi=v.quantile([.05,.5,.95]).values
        color=HIGHLIGHT.get(key,GREY)
        ax.plot([lo,hi],[y,y],lw=1.6,c=color,solid_capstyle='round')
        ax.plot(mid,y,'o',c=color,ms=4.4)
    ax.set_yticks(np.arange(len(CASES))[::-1],TAGS,fontsize=8.3)
    ax.tick_params(axis='y',length=0)
    ax.spines['left'].set_visible(False)
    ax.set(xlim=lim,ylim=(-.62,len(CASES)-.38),xlabel=label)
    ax.set_title(title,loc='left',pad=10)


def run():
    obs,k,w,rows=compare()
    u.save('joint',rows)
    v=pd.DataFrame(rows)
    print(v[['case','above_k','above_low','k_and_low','all_three','mean_sd_k']].round(5).to_string(index=False))
    fig,(a,b,c,d)=canvas()
    fig.set_size_inches(11.7,8.8)
    fig.subplots_adjust(left=.128,right=.97,bottom=.083,top=.942,hspace=.43,wspace=.55)
    x=np.linspace(1.,3.,160)
    a.plot(x,[u.n.effect_limit(i)[1]/4. for i in x],c=INK,lw=2.,label='All stationary spectra')
    for key,tag,col in [('beam','Matched Gaussian',TEAL),('bmax','Maximum Gaussian',GREY),
                        ('ring','Ring',BLUE)]:
        tab=read('racs_gaussian_derivative')
        t=tab[(tab.case==key)&(tab.snr==25)&(tab.w>=1.)]
        a.plot(t.w,t.slope*(t.snr/t.beta)**2,'o-',c=col,ms=4.5,label=tag)
    a.axhline(0.,color=GREY,lw=.8)
    a.set(xlabel='Low1 peak weight',ylabel='Normalized derivative of gain',
          ylim=(-1.55,.49),xlim=(.96,3.04))
    a.set_title('a   Fixed affine logit without selection',loc='left',pad=10)
    a.legend(loc='lower right',fontsize=8.5)
    b.axvline(w,color=INK,lw=.95,ls='--')
    b.axhline(k,color=INK,lw=.95,ls='--')
    for case,col in HIGHLIGHT.items():
        t=obs[obs.case==case]
        b.scatter(t.low,t.K_vs_TT,s=15,color=col,alpha=.77,edgecolors='none',
                  label=TAGS[CASES.index(case)])
    b.plot(w,k,'*',ms=13,c=INK,label='ACT north')
    b.set(xlabel='Training mean of low1 peak weight',ylabel='Log gain from K   [10⁻³ nat]',
          ylim=(min(-1.8,b.get_ylim()[0]),max(8.,b.get_ylim()[1]+1.35)))
    b.set_title('b   Matched synthetic comparisons',loc='left',pad=10)
    b.legend(loc='upper left',fontsize=8.3,ncol=3,handletextpad=.15,columnspacing=.65,borderaxespad=.3)
    forest(c,obs,'K_vs_TT',k,(-2.,13.7),'Log gain from K   [10⁻³ nat]',
           'c   Held-out scores in 64 trials')
    forest(d,obs,'low',w,(0.,3.55),'Training mean of low1 peak weight',
           'd   Estimated weights in the same trials')
    save(fig,'racs_prediction_noise')


if __name__=='__main__':
    run()
