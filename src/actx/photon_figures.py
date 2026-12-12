"""Projection, profile-free filter and image diagnostics from the telescope measurements."""
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter,map_coordinates
from astropy.io import fits
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.colors import AsinhNorm
from matplotlib.lines import Line2D
import matplotlib.patheffects as effects
from .figures import RESULTS,save,TEAL,BLUE,RUST,INK,GREY,AMBER,SKY
from .stress_figures import read,gray,errors
from .measure import read_sample
from .photons import centers
from .cutouts import load
from .geometry import car_xy,sample,destination
from .angular_null import components,kernel,noise_ratio
from .fetch import DERIVED,raw


def intervals():
    fig=plt.figure(figsize=(11,4.65))
    grid=fig.add_gridspec(1,2,width_ratios=[1.,1.06],wspace=.37)
    ax=fig.add_subplot(grid[0])
    ax.set_title('a   Projected ellipticity response',loc='left',pad=11)
    t=read('response_ratio').set_index('variant')
    u=read('projection_ratio')
    u=u[(u.model=='empirical')&(u.weight=='catalog')].set_index('group')
    v=read('radial_ratio')
    v=v[(v.model=='catalog')&(v.group=='all')&(v.scale=='1')&(v.weight=='catalog')].iloc[0]
    labels=['Same photons retained','Distinct photons','Empirical PSF','Bright-source PSF','ACT DR6.02',
            'CIB removed (DR6.02)','Optical center','No neighbor within 1.3','No neighbor within 3','Circular subtraction']
    series=[t.loc[j] for j in ['same_photon','baseline','emp_catalog','emp_bright','y4','cib4','opt']]
    series+=[u.loc['outside'],u.loc['isolated'],v]
    yy=np.arange(len(series),0,-1)
    ax.axvline(1,color=INK,lw=1,ls='--',alpha=.7)
    ax.tick_params(axis='y',length=0,pad=6)
    ax.spines['left'].set_visible(False)
    ax.axhspan(.5,3.5,facecolor=TEAL,alpha=.07)
    for j,(y,t) in enumerate(zip(yy,series)):
        color=GREY if j==0 else TEAL if j>=7 else BLUE
        if t.set95=='bounded':
            ax.plot([t.left,t.right],[y,y],color=color,lw=1.7)
            ax.plot([t.left,t.right],[y,y],'|',c=color,ms=7)
            ax.plot(t.alpha,y,'o',c=color,ms=6)
        else:
            ax.annotate('',(.03,y),(1.35,y),arrowprops=dict(arrowstyle='<->',lw=1,color=GREY))
            ax.text(.68,y,'Unbounded',va='center',ha='center',c=INK,fontsize=9,
                    bbox=dict(facecolor='white',edgecolor='none',pad=1))
    ax.set(yticks=yy,yticklabels=labels,ylim=(.25,10.75),xlim=(0.,1.36),
           xlabel=r'$\alpha$   with 95% Fieller set')
    ax.set_xticks(np.arange(0,1.4,.25))
    ax=fig.add_subplot(grid[1])
    ax.set_title('b   Contribution of overlapping apertures',loc='left',pad=11)
    t=read('projection_harmonics')
    u=t[(t.weight=='catalog')&(t.group=='inside')].sort_values('m')
    r=read('projection_ratio')
    r=r[(r.weight=='catalog')&(r.model=='empirical')&(r.group=='inside')].iloc[0]
    frac=[r.n/1584,r.frac_num,r.frac_den,*u.fraction]
    labels=['Host count',r'$\alpha$ numerator',r'$\alpha$ denominator']+[rf'$m={j}$   $X \times y$' for j in range(1,5)]
    y=np.array([7.5,6.,5.,3.5,2.5,1.5,.5])
    ax.barh(y,np.ones(len(y)),height=.58,color='#e9eef0')
    ax.barh(y,frac,height=.58,color=[GREY,TEAL,TEAL]+[RUST]*4)
    for j,f in enumerate(frac):
        left=f>.45
        ax.text(f+(-.024 if left else .024),y[j],f'{100*f:.1f}%',color='white' if left else INK,
                ha='right' if left else 'left',va='center',fontsize=9,fontweight='bold')
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=8)
    ax.set(ylim=(-.05,8.15),xlim=(0,1),yticks=y,yticklabels=labels,xticks=np.linspace(0,1,5),
           xticklabels=['0','25','50','75','100'],xlabel='Share of signed sum (%)')
    save(fig,'overlap')


def sky_images(b,hdul,side=1.61,sigma=.55):
    """X-ray count rate density and the unfiltered public pressure product, west to the right."""
    ii=np.linspace(-side,side,301)
    z=ii[None,:]+1j*ii[:,None]
    ra,dec=destination(b.RA_XFIT,b.DEC_XFIT,b.theta*abs(z),np.angle(z))
    n,e,w,pts,r=load(b.name,b)
    i,j=w.world_to_pixel_values(ra,dec)
    pixel=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*60
    def smooth(d):
        g=gaussian_filter(d.astype(float),sigma/pixel,mode='constant')
        return map_coordinates(g,[j,i],order=1,mode='constant',cval=np.nan)
    x=1000*smooth(n)/smooth(e)/pixel**2
    y=1.e6*sample(hdul[0].data,*car_xy(hdul[0].header,ra,dec))
    return x,y


def gallery():
    a=centers(read_sample())
    p=pd.read_csv(DERIVED/'projected_clusters.csv')
    fig=plt.figure(figsize=(10.6,5.95))
    g=fig.add_gridspec(3,4,hspace=.09,wspace=.07,height_ratios=[1,1,.08])
    idx=[681,1302,1398,617]
    side=1.61
    with fits.open(raw('y'),memmap=True) as h:
        images=[sky_images(a.loc[i],h,side=side) for i in idx]
    axes=np.empty((2,4),dtype=object)
    for j,i in enumerate(idx):
        b=a.loc[i]
        for k in range(2):
            ax=fig.add_subplot(g[k,j])
            axes[k,j]=ax
            img=images[j][k]
            cm='magma' if k==0 else 'viridis'
            vmax=np.nanpercentile(img,99.92)
            vmin=np.nanpercentile(img,2) if k==0 else min(0.,np.nanpercentile(img,1))
            norm=AsinhNorm(linear_width=.18*(vmax-vmin),vmin=vmin,vmax=vmax)
            ax.imshow(img,origin='lower',cmap=cm,norm=norm,extent=[-side,side,-side,side])
            ax.add_patch(Circle((0,0),1.3,ec='white',lw=1,fill=False,ls=(0,(4,4)),alpha=.8))
            lines=[effects.withStroke(linewidth=2.5,foreground='#121f2c')]
            ax.plot(0,0,'+',ms=11,mew=1.35,c='white',path_effects=lines)
            for _,v in p[(p.i==i)&(p.r<=1.3)].iterrows():
                pos=v.r*np.exp(1j*v.phi)
                ax.plot(pos.real,pos.imag,marker='o',mfc='none',ms=7,mew=1.1,c='white',path_effects=lines)
                if k==0:
                    ax.annotate(f'{v.z:.3f}',(pos.real,pos.imag),xytext=(0,7),textcoords='offset points',
                                ha='center',va='bottom',c='white',fontsize=8,path_effects=lines)
            ax.text(.965,.042,f'{vmin:.0f} to {vmax:.0f}',transform=ax.transAxes,ha='right',va='bottom',
                    fontsize=8.2,color='white',path_effects=lines)
            ax.set(xticks=[],yticks=[],xlim=(-side,side),ylim=(-side,side))
            for spine in ax.spines.values():
                spine.set_visible(False)
            if k==0:
                title=b.NAME.split()[1].replace('-','−')
                ax.set_title(title+'\n'+rf'$z={b.BEST_Z:.3f}$   $\theta_{{500}}={b.theta:.1f}^\prime$',pad=6,fontsize=10.3)
            if j==0:
                ax.set_ylabel(['eRASS1 counts / ks / arcmin²','ACT + Planck  $10^6 y$'][k],labelpad=7,fontsize=10.1)
    ax=fig.add_subplot(g[2,:])
    ax.axis('off')
    ax.legend(handles=[
        Line2D([],[],marker='+',c=INK,ls='none',markersize=10,label='Target center'),
        Line2D([],[],marker='o',c=INK,ls='none',mfc='none',markersize=6,label='Other eRASS1 centers'),
        Line2D([],[],ls='--',c=INK,lw=1,label=r'$1.3\,R_{500}$'),
        Line2D([],[],ls='none',label='North up, west right')],
        loc='center',ncol=4,fontsize=9.5)
    save(fig,'fields')


def shapes():
    fig=plt.figure(figsize=(10.7,6.35))
    g=fig.add_gridspec(2,3,hspace=.47,wspace=.27,height_ratios=[1.,1.1])
    g2=g[1,:].subgridspec(1,2,wspace=.53,width_ratios=[1.,1.])
    u=np.linspace(-1.,1.,401)
    z=u[None,:]+1j*u[:,None]
    d=.65
    arr=[components(z)[...,0].real,kernel(z,d).real,kernel(z,-d).real]
    lim=max(np.max(abs(v)) for v in arr)
    for i,(f,title) in enumerate(zip(arr,['a   Quadrupole term','b   Aimed at companion','c   Opposite control'])):
        ax=fig.add_subplot(g[0,i])
        ax.imshow(f,cmap=SKY,extent=[-1,1,-1,1],origin='lower',vmin=-lim,vmax=lim)
        ax.scatter([0],[0],marker='+',s=58,color=INK)
        ax.scatter([d],[0],marker='o',s=50,facecolors='none',edgecolors=INK,lw=1.5)
        ax.add_patch(Circle((0,0),1,edgecolor=INK,fill=False,lw=.7))
        ax.set_title(title,pad=8,fontsize=10.4)
        ax.axis('off')
    ax=fig.add_subplot(g2[0,0])
    row=read('null_sim')
    labels=['Narrow core','Round companion','Shift 0.02','Shift 0.05','Shift 0.10','Elliptical companion']
    key=['core','moderate','position_0.02','position_0.05','position_0.1','ell_neighbor']
    x=np.arange(6)
    colors=[TEAL,BLUE]
    for j,(device,name) in enumerate([('x','eRASS1'),('y','ACT')]):
        d0=row[(row.group=='all')&(row.device==device)].set_index('field').loc[key]
        ax.barh(x+(j-.5)*.32,d0.rms_ratio*100,height=.29,color=colors[j],label=name)
    ax.set_yticks(x,labels)
    ax.set(xlim=(0,26),ylim=(5.62,-.65),xlabel='Residual RMS / reference RMS (%)')
    ax.set_title('d   Simulated leakage',loc='left',pad=10)
    ax.legend(loc='upper right',fontsize=8.2,handlelength=1.3)
    ax.tick_params(axis='y',length=0)
    ax=fig.add_subplot(g2[0,1])
    df=read('null_sky')
    q=['aimed','reference','random','opposite']
    yy=np.arange(len(q))[::-1]
    gray(ax)
    for i,(k,name) in enumerate([('y','Baseline'),('cib4','DR6.02 without CIB')]):
        sub=df[(df.group=='single')&(df.weight=='penalty')&(df.key==k)&(df.variant=='baseline')].set_index('method').loc[q]
        errors(ax,yy+(.11 if i==0 else -.11),sub.total*1e3,sub.total_se*1e3,[BLUE,RUST][i],
               ['o','s'][i],i==0,label=name)
    ax.set(yticks=yy,yticklabels=['Aimed','Quadrupole','Random','Opposite'],
           xlabel=r'$10^3\,\langle {\rm Re}(X^* Y)\rangle$',ylim=(-.6,3.6))
    ax.set_title('e   Measured cross-moment',loc='left',pad=10)
    ax.legend(loc='upper right',fontsize=8.2)
    save(fig,'angular_filter')


if __name__=='__main__':
    intervals()
    gallery()
    shapes()
