"""Z43. Residuals over displacements, angles, and footprint restrictions."""
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
import numpy as np
from .completeness_figures import read,save,INK,TEAL,RUST,GREY,legend,lookup
from .coverage_figures import horizontal,cross,stamp

CMAP=LinearSegmentedColormap.from_list('response',[RUST,'#fcfbf8',TEAL])


def centered(tab):
    return tab.assign(angle=(tab.axis+90.)%180.-90.).sort_values('angle')


def orbit():
    fig=plt.figure(figsize=(11.6,6.8))
    grid=fig.add_gridspec(2,2,left=.085,right=.975,bottom=.105,top=.895,
        height_ratios=[1.15,1.],hspace=.59,wspace=.32)
    a=fig.add_subplot(grid[0,:])
    b=fig.add_subplot(grid[1,0])
    c=fig.add_subplot(grid[1,1])
    data=centered(read('direction_axes').query("mode=='even'"))
    z=data.pivot(index='radius',columns='angle',values='u').sort_index()
    assert z.shape==(24,48)
    high=np.ceil(abs(z.values).max()*2.)/2.
    im=a.imshow(z.values,origin='lower',cmap=CMAP,norm=TwoSlopeNorm(0.,-high,high),
        extent=(-91.875,88.125,1.125,7.125),aspect='auto',interpolation='none')
    a.scatter([0],[4.],s=108,facecolors='none',edgecolors=INK,lw=1.5)
    a.set(xticks=np.arange(-90,90,15),xlabel='Axis from increasing right ascension   [degrees]',
          yticks=np.arange(2,8),ylabel='Nominal offset   [degrees]')
    a.set_title('a   Mean of opposite shifts across the western footprint',loc='left',pad=11)
    bar=fig.colorbar(im,ax=a,pad=.015,aspect=18)
    bar.set_label('Standardized sum',labelpad=8)
    v=data[data.radius==4.]
    cross(b,False)
    b.axvspan(-7.5,7.5,color=GREY,alpha=.14,lw=0.)
    b.errorbar(v.angle,v.value*1.e3,yerr=v.se*1.e3,fmt='o',ms=3.2,lw=1.,color=TEAL)
    j=lookup(v,axis=0.)
    b.errorbar(0.,j.value*1.e3,yerr=j.se*1.e3,fmt='D',ms=5.6,color=RUST,elinewidth=1.7)
    b.set(xlabel='Axis   [degrees]',ylabel='Residual per thousand',xticks=np.arange(-90,91,30))
    b.set_title('b   All 48 axes at 4°',loc='left',pad=10)
    data=read('direction_radial')
    cross(c,False)
    for key,col,adj,label,mark in [('all',INK,-.035,'All axes','o'),('off_ra',TEAL,.035,'Outside ±7.5°','s')]:
        v=data[data.subset==key]
        c.errorbar(v.radius+adj,v.value*1.e3,yerr=v.se*1.e3,fmt=mark,ms=3.7,mec='white',
            mew=.45,lw=1.,color=col,label=label)
    c.axvline(4.,color=RUST,lw=1.,ls=':',zorder=-4)
    c.set(xlabel='Nominal offset   [degrees]',ylabel='Mean per thousand')
    c.set_title('c   Mean across axes',loc='left',pad=10)
    c.margins(y=.20)
    c.legend(ncol=2,fontsize=8.8,frameon=False,loc='upper right')
    save(fig,'direction_scan')


def footprint():
    names=['All pairs','Both signs','All axes at 4°','Whole ±7° square']
    rules=['all','axis','orbit','square']
    q=read('direction_clear').query('axis==0.')
    t=read('direction_clear_focus')
    fig,(a,b,c)=plt.subplots(1,3,figsize=(12.1,4.8),gridspec_kw={'width_ratios':[.85,1.,1.]})
    fig.subplots_adjust(left=.14,right=.98,top=.795,bottom=.185,wspace=.35)
    styles=[('ra','Right ascension',RUST,'D'),('off_ra','Mean outside ±7.5°',TEAL,'o')]
    legend(fig,[v[1:] for v in styles])
    horizontal(a,names)
    for ax in (b,c):
        horizontal(ax,['']*len(names))
        cross(ax)
    total=lookup(q,rule='all').pairs
    for y,key in enumerate(rules[::-1]):
        x=lookup(q,rule=key)
        p=x.pairs/total*100.
        a.barh(y,p,height=.47,color=INK)
        a.text(p+2.5,y,f'{p:.1f}',color=INK,size=9.3,va='center')
        for j,(group,label,col,marker) in enumerate(styles):
            m=lookup(t,rule=key,group=group)
            v=y+.15*(1-2*j)
            stamp(b,m.value*1.e3,v,m.se*1.e3,82,col,marker)
            stamp(c,m.delta*1.e3,v,m.delta_se*1.e3,82,col,marker)
    a.set(xlabel='Right ascension pairs retained   [%]',xlim=(0,123),xticks=[0,25,50,75,100])
    a.set_title('a   Footprint clearance',loc='left',pad=10)
    b.set_title('b   4° residual',loc='left',pad=10)
    c.set_title('c   Change from all pairs',loc='left',pad=10)
    for ax in (b,c):
        ax.set_xlabel('Signed counts per thousand')
    save(fig,'direction_clear')


if __name__=='__main__':
    orbit()
    footprint()
