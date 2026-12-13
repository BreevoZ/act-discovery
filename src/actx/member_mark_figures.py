"""Z34. Survey attributes, companion counts and the selection counterexample."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,TEAL,RUST,INK,GREY,lookup,legend
from .shell_figures import rows
from .square_figures import interval
from .rank_figures import cross
from . import member_selection as sim

STYLE=[('Ordinary y',BLUE,'o'),('One CIB constraint',TEAL,'s')]
FIELDS=['y4','cib4']
LAWS=[('Symmetric',BLUE,'o'),('Rare high state',RUST,'D'),('Gamma',TEAL,'s')]


def counterexample():
    t=read('member_selection')
    t=t[(t.term=='residual')&(t.emission=='entire')]
    fig,(a,b)=plt.subplots(1,2,figsize=(11.55,4.98))
    fig.subplots_adjust(left=.095,right=.981,top=.792,bottom=.146,wspace=.485)
    legend(fig,LAWS)
    x=np.linspace(.35,1.,101)
    y=[6.8,5.8,4.8,3.8,2.8,1.55,.55]
    keys=['unit','near','far','proxy','joint','known','all']
    for j,(law,(_,c,mark)) in enumerate(zip(sim.LAWS,LAWS)):
        a.plot(x,sim.expected(law,x),lw=1.65,color=c)
        z=t[(t.law==law)&(t.model=='unit')]
        a.errorbar(z.retained,z['mean'],yerr=1.96*z.mc,fmt=mark,c=c,capsize=2.5,
                   mec='white',mew=.55,zorder=3,ms=6)
        for k,u in zip(keys,y):
            r=lookup(t,model=k,law=law,retained=.45)
            level=u+.23-.23*j
            b.errorbar(r['mean'],level,xerr=1.96*r.mc,fmt=mark,c=c,capsize=2.,
                       mec='white',mew=.5,zorder=3,ms=5.2)
    cross(a,False)
    a.set(xlim=(.338,1.03),ylabel='Unpredicted covariance',xlabel='Probability a source is observed')
    a.set_title('a   Equal emission per source',loc='left',pad=12)
    b.axhline(2.175,color=GREY,lw=.7,alpha=.4)
    rows(b,y,['Counts','+ near','+ far','+ proxy','+ proxy and near','+ known if seen','+ all missing'],
         'Unpredicted covariance','b   At 45% sampling')
    save(fig,'member_selection')

def transfer():
    d=read('member_mark_models')
    t=read('member_mark_pixel')
    fig,(a,b)=plt.subplots(1,2,figsize=(11.35,5.8))
    fig.subplots_adjust(left=.2,right=.98,top=.828,bottom=.13,wspace=.13)
    legend(fig,STYLE)
    key=['base','shuffle','U','cap','DIZL','N','UF','UH','UN','UNFH','UNFHx']
    names=['Common profile','Shuffled U','Local completeness U','U with C capped','Survey weight',
           'Close count N','U + far count','U + projected count','U + N','U + all counts','+ interaction']
    ticks=[11,9.6,8.6,7.6,6.6,5.2,4.2,3.2,1.8,.8,-.2]
    for j,field in enumerate(FIELDS):
        _,c,mark=STYLE[j]
        for k,y in zip(key,ticks):
            u=lookup(d,model=k,case='main',field=field,outside=0)
            v=lookup(t,contrast='level',model=k,field=field,outside=0,width=6)
            level=y+.145-.29*j
            interval(a,level,u,c,mark,value='pred',se='pred_se')
            interval(b,level,v,c,mark,scale=1.e4)
    for ax in (a,b):
        for y in [10.3,5.9,2.5]:
            ax.axhline(y,color=GREY,lw=.7,alpha=.33)
        ax.axhspan(1.38,2.22,color=BLUE,lw=0,alpha=.06)
    rows(a,ticks,names,r'Predicted response   [$10^{-9}$ in y]','a   Pair prediction')
    rows(b,ticks,['']*len(ticks),r'Fraction of map power saved   [$10^{-4}$]','b   Held-out pixels')
    save(fig,'member_mark_transfer')


def components():
    d=read('member_mark_budget')
    styles=[('Average over orders',BLUE,'s'),('Shared slope after adjustment',RUST,'D')]
    fig,(a,b)=plt.subplots(1,2,figsize=(11.6,4.9))
    fig.subplots_adjust(left=.215,right=.98,top=.785,bottom=.14,wspace=.19)
    legend(fig,styles)
    y=[5.2,4.2,3.2,2.2,.9]
    for j,(ax,field) in enumerate(zip((a,b),FIELDS)):
        for row,key in zip(y,['L','D','I','Z','joint']):
            for i,(_,c,mark) in enumerate(styles):
                if key=='joint' and i:
                    continue
                term=['orders','partial'][i] if key!='joint' else 'total'
                r=lookup(d,term=term,attribute=key,model='DIZL',case='main',field=field,width=6)
                interval(ax,row+.14-i*.28 if key!='joint' else row,r,
                     c if key!='joint' else INK,mark if key!='joint' else 'o')
        ax.axhline(1.54,color=GREY,lw=.8,alpha=.38)
        names=['Local completeness','Stratum and tile scale','Imaging','Redshift success','Full weight gain']
        rows(ax,y,names if not j else ['']*len(y),r'Change in prediction   [$10^{-9}$ in y]',
             ['a   Ordinary y','b   One CIB constraint'][j])
    save(fig,'member_mark_terms')

def controls():
    t=read('member_mark_comparison')
    fig,axes=plt.subplots(1,3,figsize=(12.15,5.28))
    fig.subplots_adjust(left=.185,right=.982,top=.80,bottom=.15,wspace=.185)
    legend(fig,STYLE)
    ys=[7.5,6.5,5.5,4.25,3.25,2.,1.,0.]
    names=['All anchors','Redshift below .75','Redshift at least .75','95% usable area',
           'At least three tiles','Pre-mask sample','Mask in test','Mask in both']
    items=['main','low','high','strict','deep','select5','mask5','mask5']
    labels=['a   Local minus shuffled','b   Close minus far','c   Residual']
    keys=['completeness','neighbors','remainder']
    for j,(ax,key) in enumerate(zip(axes,keys)):
        for k,(y,item) in enumerate(zip(ys,items)):
            for i,field in enumerate(FIELDS):
                _,col,mark=STYLE[i]
                r=lookup(t,contrast=key,field=field,case=item,width=6,outside=int(k==7))
                interval(ax,y+.14-.28*i,r,col,mark)
        for y in [4.875,2.625]:
            ax.axhline(y,color=GREY,lw=.8,alpha=.36)
        rows(ax,ys,names if not j else ['']*len(ys),r'Response   [$10^{-9}$ in y]',labels[j])
    save(fig,'member_mark_controls')


if __name__=='__main__':
    transfer()
    components()
    controls()
    counterexample()
