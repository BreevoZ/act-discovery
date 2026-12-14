"""Z42. Detector leverage and the contributions to the change at four degrees."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,INK,TEAL,RUST,GREY,BLUE,legend,lookup
from .coverage_figures import horizontal,cross,stamp


def west(name):
    return read('detector_'+name).query("area=='west' and field=='clean'")


def attribution():
    p=west('profile').query("tag=='even4'")
    q=west('mask').query("tag=='even4' and design=='local' and metric=='residual'")
    r=west('footprint').query("tag=='even4' and design=='local'")
    fig,axes=plt.subplots(1,3,figsize=(12.7,4.7),gridspec_kw={'width_ratios':[1.25,.96,1.]})
    fig.subplots_adjust(left=.10,right=.981,top=.79,bottom=.19,wspace=.52)
    a,b,c=axes
    styles=[('observed','Observed',BLUE,'o'),('predicted','Angular average',TEAL,'s'),
            ('residual','Residual',RUST,'D')]
    legend(fig,[v[1:] for v in styles])
    horizontal(a,['Ordinary','Reweighted','Strict','Strict less\nreweighted'])
    horizontal(b,['Subtraction\nonly','Inpainting\nonly','Both','Union'])
    horizontal(c,['Common A','Common B','Fixed C','Fixed CB','Fixed D'])
    for ax in axes:
        cross(ax)
        ax.set_xlabel('Counts per thousand',labelpad=6)
    for y,name in enumerate(['local','strict','compose','main']):
        for i,(metric,label,col,mark) in enumerate(styles):
            x=lookup(p,design=name,metric=metric)
            stamp(a,x.value*1000.,y+(1-i)*.257,x.se*1000.,73,col,mark)
    for y,name in enumerate(['union','intersection','I_only','S_only']):
        x=lookup(q,mask=name)
        stamp(b,x.value*1000.,y,x.se*1000.,73,RUST,'D')
    for y,name in enumerate(['D','CB','C','B','A']):
        x=lookup(r,foot=name)
        stamp(c,x.value*1000.,y,x.se*1000.,x.groups,RUST,'D')
        c.text(-.07,y,str(int(x.groups)),ha='right',va='center',color=GREY,fontsize=9.)
    a.set_title('a   Effect of coverage',loc='left',pad=12)
    b.set_title('b   Residual by mask',loc='left',pad=12)
    c.set_title('c   Geographic selection',loc='left',pad=12)
    c.set(xlim=(-2.4,.05),xticks=[-2.,-1.5,-1.,-.5,0.])
    save(fig,'detector_attribution')


def leverage():
    tab=read('detector_objects')
    p=west('deletion').query("design=='local'")
    fig,(a,b)=plt.subplots(1,2,figsize=(11.,5.2),gridspec_kw={'width_ratios':[1.1,1.]})
    fig.subplots_adjust(left=.083,right=.975,top=.818,bottom=.155,wspace=.30)
    for ax in (a,b):
        cross(ax,False)
    x=(tab.obs_left-tab.pred_left)*1.e6
    y=(tab.obs_right-tab.pred_right)*1.e6
    cross(a)
    labels=[('Neither',GREY,'o'),('−4° only',BLUE,'<'),('+4° only',TEAL,'>'),('Both',RUST,'D')]
    legend(fig,labels)
    for k,(label,color,mark) in enumerate(labels):
        use=((tab.left_code>0)*1+2*(tab.right_code>0))==k
        a.scatter(x[use],y[use],s=15 if k==0 else 29,color=color,marker=mark,
                  alpha=.5 if k==0 else .8,lw=.45,edgecolor='white')
    a.set(xlabel='−4° contribution per million',ylabel='+4° contribution per million')
    a.set_title('a   Actual proximity of each detection',loc='left',pad=12)
    for order,color,label,mark in [('absolute',INK,'Largest magnitude','o'),
            ('negative',RUST,'Most negative','v'),('positive',TEAL,'Most positive','^')]:
        r=p[p.order==order].sort_values(by='k')
        b.plot(np.r_[0,r.k],np.r_[tab.local.sum(),r.value]*1.e3,lw=1.6,marker=mark,
               ms=5.5,mec='white',mew=.6,color=color,label=label)
    b.set_xscale('symlog',linthresh=1)
    b.set_xticks([0,1,2,5,10,20,50,100],['0','1','2','5','10','20','50','100'])
    b.set(xlabel='Detections removed',ylabel='Remaining residual per thousand')
    b.set_title('b   Joint deletion at fixed optical weights',loc='left',pad=12)
    b.legend(frameon=False,fontsize=9.,loc='upper left')
    save(fig,'detector_leverage')


if __name__=='__main__':
    attribution()
    leverage()
