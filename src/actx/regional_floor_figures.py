"""Z24g. Where leverage alone predicts severe regional testing errors."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY
from .even_figures import heading


def run():
    main=read('regional_floor')
    main=main[(main.draws==0)&(main['case']=='survey')&(main.width==36)]
    base=main[main.risk==0.].set_index('family')
    stronger=main[main.risk==.05].set_index('family')
    test=read('regional_trials')
    f,(a,b)=plt.subplots(1,2,figsize=(11.1,4.83))
    f.subplots_adjust(left=.076,right=.983,bottom=.183,top=.85,wspace=.275)
    groups=['Z1','Z5','Z18','Z19','Z24']
    x=np.arange(len(groups))
    opts=[(base,'floor_equal','Equal groups, ceiling',GREY),
          (base,'floor_independent','Survey weights, ceiling',TEAL),
          (stronger,'floor_independent','Survey weights, tighter cutoff',RUST)]
    for j,(frame,col,label,color) in enumerate(opts):
        a.bar(x+(j-1)*.23,100.*frame.loc[groups,col].values,.215,color=color,label=label)
    a.set_xticks(x,[f'{tag}\n{int(base.loc[tag,"tests"]):,}' for tag in groups])
    a.legend(loc='upper left',fontsize=8.2,ncol=1,handlelength=1.25)
    a.set_ylim(0,139)
    a.set_yticks([0,20,40,60,80,100])
    a.axhline(5.,color=INK,ls='--',lw=.8)
    heading(a,'a   Predicted floor at 36°','Control family and number of tests',
            'Minimum rejection  [%]')
    names=['uniform','independent','survey','balanced','low_power','high_power','coherent']
    labels=['Equal','Survey','Survey\n+ corr.','Balanced\n+ corr.',r'$d^{0.5}$',r'$d^{1.5}$','Shared\nsky']
    z=np.arange(len(names))
    for i,(method,label,c) in enumerate([('student','Standard t',RUST),
                                       ('model','Model tail',BLUE)]):
        h=test[test.method==method].set_index('case').loc[names]
        b.bar(z+(i-.5)*.37,100.*h.rate.values,.34,color=c,label=label)
        b.errorbar(z+(i-.5)*.37,100.*h.rate.values,yerr=196.*h.mc.values,
                   color=INK,capsize=1.9,lw=.9,fmt='none')
    b.set_xticks(z,labels,fontsize=8)
    b.axvline(3.5,c=GREY,alpha=.45,lw=.75)
    b.axhline(5.,color=INK,ls='--',lw=.8)
    b.margins(y=.24)
    b.legend(loc='upper left',fontsize=8.6,ncol=2,handlelength=1.25)
    heading(b,'b   Bonferroni simulation, 16 groups',
            'Variance model and dependence','Family rejected at 5%  [%]')
    save(f,'regional_floor')


if __name__=='__main__':
    run()
