"""Z90. Characteristic ratios and transferred ASKAP separation distributions."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup,INK
from .microwave_center_figures import canvas

MODELS=[('gaussian','Single Gaussian',RUST,'--'),('mixture','Two scales',TEAL,'-')]


def chart(figaxes,target,source,label):
    a,b=figaxes
    curves=read('racs_dispersion_shape_curve')
    grids=read('racs_dispersion_shape_response')
    data=curves[(curves.target==target)&(curves['case']=='main')]
    g=grids[grids.target==target].groupby('mode')
    x=data['mode'].values
    r=data.ratio.values
    np.testing.assert_equal(np.sort(grids['mode'].unique()),x)
    if not (g.valid.sum().values==9).all():
        raise ValueError('response support')
    for k,txt,col,ls in MODELS:
        a.plot(x,data[k],color=col,lw=1.8,ls=ls,label=txt)
    a.errorbar(x,r,yerr=[r-g.low.min().values,g.high.max().values-r],
              fmt='o',color=INK,ms=3.5,capsize=2,lw=1.,label='Measured')
    for mode in [8,16]:
        a.axvline(mode,lw=.7,c=GREY,ls=':',alpha=.65)
    a.axhline(0.,c=GREY,lw=.8)
    a.set(xlabel='Mode t   [inverse log ratio]',ylabel='Relative amplitude R(t)',
          xticks=[4,8,12,16,20,24])
    a.set_title(label[0]+'   ACT '+target+' · local fit',loc='left',pad=9)
    points=read('racs_dispersion_shape_survival')
    b.axhline(0.,c=GREY,lw=.9)
    for k,txt,col,ls in MODELS:
        y=points[(points.target==target)&(points.source==source)&(points.method==k)]
        b.plot(y.threshold,100.*y.residual,color=col,ls=ls,marker='o' if k=='mixture' else 's',
               ms=3.4,lw=1.6,label=txt)
    b.set_title(label[1]+'   '+source.capitalize()+' fit applied to '+target,loc='left',pad=9)
    b.set(xscale='log',ylim=(-6.,9.),xlabel='Separation threshold   [log units]',
          ylabel='Predicted − observed   [pp]')
    b.set_xticks([.01,.025,.05,.1,.2,.4,.6],['.01','.025','.05','.10','.20','.40','.60'])


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.087,right=.97,top=.875,hspace=.63,wspace=.33)
    chart((a,c),'south','north','ac')
    chart((b,d),'north','south','bd')
    bottom=min(a.get_ylim()[0],b.get_ylim()[0])
    top=max(a.get_ylim()[1],b.get_ylim()[1])
    for ax in [a,b]:
        ax.set_ylim(bottom,top)
    keys,names=a.get_legend_handles_labels()
    fig.legend(keys,names,loc='upper center',bbox_to_anchor=(.52,.988),ncol=3)
    save(fig,'racs_broadening')


if __name__=='__main__':
    run()
