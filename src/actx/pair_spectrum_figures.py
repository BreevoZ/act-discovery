"""Z32. Dependence between the ACT y product difference and deprojected temperature."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,TEAL,RUST,INK,GREY,lookup,legend
from .shell_figures import rows
from .square_figures import interval
from .rank_figures import cross


def displacements():
    b=read('pair_angle_curve').query("case=='low' & method=='fill'")
    stats=lookup(read('pair_spectrum_transfer'),case='low',field='delta',model='primary')
    t=b['T'].to_numpy()*1000.
    y=b.delta.to_numpy()*1000.
    v=stats.gain*t
    far=b.far.eq(1).to_numpy()
    zero=b.ra_arcmin.eq(0).to_numpy()
    x=b.ra_arcmin.to_numpy()
    near=abs(x)<=45.
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11.4,4.6),sharey=True)
    fig.subplots_adjust(left=.087,right=.98,top=.87,bottom=.15,wspace=.12)
    for plot in [ax,bx]:
        cross(plot,False)
        plot.axvline(0,c=GREY,lw=.85,alpha=.5)
    ax.scatter(t[far],y[far],s=14,color=BLUE,alpha=.50,lw=0,label='Displaced by 2°–6°')
    u=np.linspace(min(t)-12.,max(t)+8.,150)
    ax.plot(u,stats.gain*u,c=INK,lw=1.5,label='Predicted from remote maps')
    ax.scatter(t[zero],y[zero],s=76,color=RUST,ec='white',lw=.6,marker='D',zorder=5,
               label='Actual alignment')
    ax.set_title('a   Shared fluctuations below redshift 0.75',loc='left',pad=12)
    ax.set_xlabel(r'Temperature after thermal SZ deprojection   [nK]',labelpad=6)
    ax.set_ylabel(r'Constrained minus ordinary y   [$10^{-9}$]',labelpad=6)
    ax.legend(loc='upper right',handlelength=1.45)
    for data,c,label in [(y,RUST,'Map difference'),(v,INK,'Predicted part'),
                          (y-v,TEAL,'Remainder')]:
        bx.plot(x[near],data[near],c=c,lw=1.7,label=label)
        bx.scatter(0.,data[zero],s=28,color=c,ec='white',lw=.7,zorder=3)
    bx.set_xlabel('Shift in right ascension   [arcmin]',labelpad=6)
    bx.set_title('b   Near the original positions',loc='left',pad=12)
    bx.set_xticks(np.arange(-45,46,15))
    bx.legend(loc='upper right',handlelength=1.45)
    save(fig,'pair_displacement')


def slope():
    t=read('pair_fine_gain').query("case=='low'")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11.8,4.44))
    fig.subplots_adjust(left=.084,right=.98,top=.856,bottom=.16,wspace=.275)
    for plot in [ax,bx]:
        cross(plot,False)
        plot.set_xlabel(r'Multipole  $\ell$',labelpad=6)
    for key,label,c in [('coarse','500-wide bands',GREY),('primary','50-wide bands',BLUE),
                        ('gradient','50-wide, sky gradients',RUST)]:
        z=t[t.model==key]
        ax.step(z.ell,z.gain,where='mid',color=c,lw=1.20 if key=='gradient' else 1.8,
                ls='--' if key=='gradient' else '-',label=label)
    ax.set_title('a   Remote prediction for the low-redshift sample',loc='left',pad=11)
    ax.set_ylabel(r'Slope of y difference on temperature   [$10^{-9}$/nK]')
    ax.legend(loc='upper left')
    z=t[t.model=='primary']
    raw=z.delta.to_numpy()*1000.
    v=z.residual.to_numpy()*1000.
    for data,c,label in [(raw,RUST,'Map difference'),(raw-v,INK,'Predicted part'),
                          (v,TEAL,'Remainder')]:
        bx.step(z.ell+25,data.cumsum(),where='post',lw=1.7,color=c,label=label)
    bx.set_title('b   Cumulative contribution',loc='left',pad=11)
    bx.set_ylabel(r'Constrained minus ordinary y   [$10^{-9}$]')
    bx.legend(loc='center right')
    save(fig,'pair_fine_gain')


def spectral():
    levels=read('pair_fine_total')
    base=read('pair_spectrum_residual').query("model=='primary' and width==6")
    fig,axes=plt.subplots(1,2,figsize=(11.6,6.))
    fig.subplots_adjust(left=.215,right=.98,top=.829,bottom=.111,wspace=.13)
    styles=[('Direct',RUST,'o'),('After temperature regression',TEAL,'s')]
    legend(fig,styles)
    for ax,code,label in zip(axes,['delta','y4'],
          ['a   Constrained minus ordinary y','b   Ordinary y']):
        pos=[]
        lines=[]
        y=10.
        for key,tag in [('low','Low'),('high','High'),('main','Together')]:
            for band,name in [(None,'All, one slope'),('common','Common band'),('inner','500–3500')]:
                if band is None:
                    v=lookup(base,case=key,field=code)
                else:
                    v=lookup(levels,case=key,model='primary',method='fill',field=code,band=band)
                pos.append(y)
                lines.append(tag+'    '+name)
                for h,(_,color,m) in enumerate(styles):
                    interval(ax,y+.157-.314*h,v,color,m,value='value' if h else 'raw',
                             se='se' if h else 'raw_se')
                y-=1.
            if key!='main':
                ax.axhline(y,c=GREY,lw=.7,alpha=.45)
            y-=1.
        rows(ax,pos,lines if code=='delta' else ['']*len(pos),
              r'Response   [$10^{-9}$ per expected center]',label)
    save(fig,'pair_fine_comparison')


if __name__=='__main__':
    displacements()
    slope()
    spectral()
