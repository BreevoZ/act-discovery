"""Figures for the spherical pair methods and their application to ACT and WH24."""
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.colors import LinearSegmentedColormap
from .figures import INK,TEAL,BLUE,AMBER,RUST,GREY,SKY,save,RESULTS,DERIVED
from .two_center import flat
from .kernel_norm import positive_area


def panel(ax,label):
    ax.set_title(label,loc='left',pad=9)


def kernels():
    fig,axes=plt.subplots(2,3,figsize=(9.6,6.45),gridspec_kw=dict(left=.09,right=.93,top=.93,bottom=.10,
                                                                    hspace=.25,wspace=.1))
    g=np.linspace(-1,1,501)
    x,y=np.meshgrid(g,g)
    d=g[1]-g[0]
    for i,axis in enumerate([False,True]):
        for j,p in enumerate([1,2,3]):
            k=flat(x,y,.5,p=p,axis=axis)/positive_area(.5,p,axis)
            ax=axes[i,j]
            m=np.abs(k).max()
            v=np.ma.masked_where(x*x+y*y>1,k/m)
            im=ax.imshow(v,origin='lower',extent=(-1-d/2,1+d/2,-1-d/2,1+d/2),
                         cmap=SKY,vmin=-1,vmax=1,interpolation='none')
            ax.add_patch(Circle((0,0),1,facecolor='none',edgecolor=INK,lw=.65,alpha=.6))
            ax.scatter([-.5,.5],[0,0],s=27,marker='o',edgecolors='white',color=INK,lw=.9,zorder=5)
            ax.set(xticks=[-1,-.5,0,.5,1],yticks=[-1,-.5,0,.5,1],xlim=(-1.01,1.01),ylim=(-1.01,1.01))
            ax.spines[['left','bottom']].set_visible(False)
            ax.tick_params(length=0,pad=3)
            ax.tick_params(labelbottom=bool(i),labelleft=(j==0))
            if i==0:
                panel(ax,('a','b','c')[j]+f'   Order {p}')
            else:
                panel(ax,('d','e','f')[j]+f'   Order {p} + midpoint null')
            if not j:
                ax.set_ylabel(r'Perpendicular distance / $d$')
    fig.text(.505,.02,'Distance along the pair axis / '+r'$d$',ha='center',fontsize=11)
    cb=fig.colorbar(im,cax=fig.add_axes([.95,.24,.012,.54]),ticks=[-1,-.5,0,.5,1])
    cb.set_label('Weight / peak absolute weight',labelpad=9)
    save(fig,'pair_filters')


def diverging_norm(low,high,lin):
    if lin:
        norm=mpl.colors.AsinhNorm(linear_width=lin,vmin=low,vmax=high)
    else:
        norm=mpl.colors.Normalize(vmin=low,vmax=high)
    zero=float(norm(0.))
    cmap=LinearSegmentedColormap.from_list('whitezero',[(0.,'#214d85'),(zero*.55,'#89bcd3'),(zero,'#faf9f3'),
                      (zero+.36*(1-zero),'#edb461'),(zero+.70*(1-zero),'#c35134'),(1.,'#681631')],N=512)
    return norm,cmap


def pair_stack():
    with np.load(DERIVED/'aligned_spec.npz') as d:
        near,side=d['values']
        use,g=d['use'],d['grid']
    y,a,b,c=near-side
    fig=plt.figure(figsize=(11,6.3))
    gs=fig.add_gridspec(2,3,left=.07,right=.98,top=.94,bottom=.14,hspace=.47,wspace=.12)
    first=(-.16,3.8,.11,[-.15,0,.25,1,3])
    opts=[('a   Nearby pairs',near[0],first),('b   Control pairs',side[0],first),
          ('c   ACT difference',y,(-.16,.48,0,[-.15,0,.15,.30,.45])),
          ('d   Endpoint model',a,(-.015,.17,0,[0,.04,.08,.12,.16])),
          ('e   Other catalog entries',b+c,(-.025,.05,0,[-.02,0,.02,.04])),
          ('f   Difference after model',y-a-b-c,(-.16,.34,0,[-.15,0,.15,.3]))]
    dt=(g[1]-g[0])/2
    for j,(desc,z,(lo,hi,lin,ticks)) in enumerate(opts):
        ax=fig.add_subplot(gs[j//3,j%3])
        norm,cmap=diverging_norm(lo,hi,lin)
        img=np.full(use.shape,np.nan)
        img[use]=z
        im=ax.imshow(img,extent=(-1-dt,1+dt,-1-dt,1+dt),norm=norm,cmap=cmap,
                     origin='lower',interpolation='none')
        ax.scatter([-.5,.5],[0.,0.],marker='+',s=62,c='white',linewidth=2.1)
        ax.scatter([-.5,.5],[0.,0.],marker='+',s=48,c=INK,linewidth=.95)
        ax.set(xlim=(-.85,.85),ylim=(-.575,.575),xticks=[-.5,0,.5],yticks=[-.5,0,.5])
        ax.spines[['left','bottom']].set_visible(False)
        ax.tick_params(length=0,pad=2,labelleft=(j%3==0))
        if j%3==0:
            ax.set_ylabel(r'Perpendicular / $d$')
        panel(ax,desc)
        xx,yy,w,h=ax.get_position().bounds
        cb=fig.colorbar(im,cax=fig.add_axes([xx+.035,yy-.063,w-.07,.012]),orientation='horizontal',ticks=ticks)
        cb.ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda u,pos: f"{u:g}"))
        cb.ax.tick_params(labelsize=8,pad=2,length=2)
        cb.minorticks_off()
    fig.text(.525,.02,r'Pair axis / $d$    •    All color scales in $10^{-6}$ Compton $y$',ha='center',fontsize=10)
    save(fig,'pair_sky')


def measurements():
    d=pd.read_csv(RESULTS/'sky_jack.csv')
    d=d[d.variant=='baseline']
    t=pd.read_csv(RESULTS/'optical_three_point.csv')
    fig,axs=plt.subplots(1,2,figsize=(10.,4.2),gridspec_kw=dict(wspace=.37))
    ax=axs[0]
    panel(ax,'a   Pressure contrast')
    x=np.arange(6)
    ax.axvspan(2.5,5.5,color=BLUE,alpha=.055,lw=0)
    ax.axhline(0,color=GREY,lw=.9)
    for dx,kind,c,marker,label in [(-.19,'observed',INK,'o','ACT'),(0,'prediction',AMBER,'s','Catalog model'),
                                  (.19,'residual',TEAL,'D','Residual')]:
        r=d[d.kind==kind]
        ax.errorbar(x+dx,r.estimate*100,r.se*100,fmt=marker,c=c,ms=5,capsize=2.2,label=label)
    ax.set_ylabel(r'Near $-$ control  [$10^{-8}$ Compton $y$]')
    ax.set(xticks=x,xticklabels=[1,2,3,1,2,3],xlim=(-.6,5.6),ylim=(-2.65,6.25))
    ax.text(1,-2.18,'Two endpoints',ha='center',fontsize=9)
    ax.text(4,-2.18,'+ midpoint null',ha='center',fontsize=9)
    ax.set_xlabel('Filter order')
    ax.grid(axis='y',alpha=.12)
    ax.legend(loc='upper right',handlelength=1.1)
    ax=axs[1]
    panel(ax,'b   Optical third objects')
    order=['associated_spec','common_spec','disjoint','large_eta','unrelated','odd']
    labels=['Fiducial','Shared window','Disjoint pairs','Wider pairs','Far in redshift','Odd control']
    ax.axvline(0,color=GREY,lw=.9)
    for i,col,marker,shift in [(1,INK,'o',-.12),(3,TEAL,'D',.12)]:
        b=t[t.order==i].set_index('variant').loc[order]
        ax.errorbar(1000*b.difference,np.arange(len(order))+shift,xerr=b.se*1000,fmt=marker,
                    c=col,label=f'Order {i}',ms=5,capsize=2.2)
    ax.set(yticks=np.arange(len(labels)),yticklabels=labels,ylim=(len(labels)-.35,-.65))
    ax.set_xlabel('Excess weighted count per 1,000 pairs')
    ax.grid(axis='x',alpha=.12)
    ax.legend(loc='lower right',handlelength=1.1)
    save(fig,'pair_measurements')


def constraints():
    d=pd.read_csv(RESULTS/'sky_shape.csv')
    data=pd.read_csv(RESULTS/'endpoint_response.csv')
    fig,axs=plt.subplots(1,2,figsize=(10.,4.05),gridspec_kw=dict(wspace=.33))
    ax=axs[0]
    panel(ax,'a   Offset of both endpoint centers')
    ax.axhline(0,c=INK,lw=.7)
    ax.axvline(0,c=INK,lw=.7)
    v=data[(data['filter']=='pair')&(data.shear==0)&(data.variant=='change')]
    for p,c,m in [(1,RUST,'o'),(2,BLUE,'s'),(3,TEAL,'D')]:
        b=v[v.order==p]
        xx=np.r_[b['shift'],0.]
        ids=xx.argsort()
        ax.plot(xx[ids],100*np.r_[b.near,0][ids],c=c,marker=m,ms=4.5,label=f'Order {p}')
    ax.set_xlabel(r'Inward shift / $\theta_{500}$')
    ax.set_ylabel(r'Induced response  [$10^{-8}$ Compton $y$]')
    ax.legend(loc='upper left')
    ax.grid(axis='y',alpha=.14)
    ax=axs[1]
    panel(ax,'b   Fitted narrow bridge')
    order=['tube','tube_deformation','tube_blob_deformation']
    names=['Bridge alone','Add shifts and\nstretches','Also add round\nmidpoint source']
    ax.axvline(0,color=INK,lw=.9)
    for j,(field,c,label) in enumerate([('observed',GREY,'Before model'),('residual',TEAL,'After model')]):
        a=d[(d.field==field)&(d.width==.10)].set_index('model').loc[order]
        ax.errorbar(100*a.tube,np.arange(3)+j*.18-.09,xerr=100*a.tube_se,c=c,fmt=['o','D'][j],ms=5,capsize=3,label=label)
    ax.set(yticks=np.arange(3),yticklabels=names,ylim=(2.75,-.47))
    ax.set_xlabel(r'Intrinsic peak  [$10^{-8}$ Compton $y$]')
    ax.legend(loc='lower center',ncol=2,handlelength=1.,columnspacing=1.)
    ax.grid(axis='x',alpha=.12)
    save(fig,'pair_stress')


if __name__=='__main__':
    kernels()
    pair_stack()
    measurements()
    constraints()
