"""Z113. Isolate the band, change telescopes and transfer a weighting rule."""
import numpy as np
import matplotlib.pyplot as plt
from .racs_peak_figures import point,finish,AREAS
from .completeness_figures import read,save,lookup,BLUE,TEAL,RUST,GREY,INK
from .figures import SKY


def paired(ax,data,rows,styles,title,lim):
    for j,(label,where,color,mark) in enumerate(styles):
        for i,(_,key) in enumerate(rows):
            r=lookup(data,score='log',**where,**key)
            point(ax,len(rows)-i-.85-.3*j,r,color,mark,label if i==0 else None)
    finish(ax,[r[0] for r in rows],title)
    ax.set_xlim(lim)


def surface(fig,ax,tab,title):
    m=tab.pivot(index='mid',columns='low',values='log_gain')
    x=m.columns.values
    y=m.index.values
    z=m.values
    if z.shape!=(9,9) or not np.isfinite(z).all():
        raise ValueError('incomplete lattice')
    image=ax.pcolormesh(x,y,z,cmap=SKY.reversed(),vmin=-7.2,vmax=7.2,shading='nearest')
    fig.colorbar(image,ax=ax,pad=.035,fraction=.055,ticks=np.arange(-6,7,2),label='Gain over TT   [10⁻³ nat]')
    ax.contour(x,y,z,levels=[0],colors=[GREY],linewidths=1.1)
    for p,q,tag in [(0,0,'TT'),(1,0,'PT'),(1,1,'PP'),(0,1,'TP')]:
        ax.plot(p,q,'o',ms=5.5,mec=INK,mfc='white')
        ax.annotate(tag,(p,q),xytext=(5,-3.2),textcoords='offset points',fontsize=8.2,
                    bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=.7))
    i,j=np.unravel_index(z.argmax(),z.shape)
    ax.plot(x[j],y[i],'*',mfc='white',mec=INK,ms=12)
    ticks=[-.5,0,.5,1.,1.5]
    ax.set(xlabel='Low1 weight',ylabel='Mid weight',xticks=ticks,yticks=ticks)
    ax.set_title(title,loc='left',pad=8)


def run():
    fig,axes=plt.subplots(3,2,figsize=(11.6,10.8))
    fig.subplots_adjust(left=.13,right=.967,top=.956,bottom=.069,hspace=.595,wspace=.61)
    a,b,c,d,e,f=axes.ravel()
    t=read('racs_peak_bands_main')
    q=read('racs_peak_legacy_main')
    u=read('racs_peak_surface')
    w=read('racs_peak_transfer_weights')
    z=read('racs_peak_transfer_main')
    paired(a,t,[(tag,dict(term=k)) for tag,k in [('Low1','low'),('Mid','mid'),
           ('Mid − low1','diff'),('Interaction','interaction')]],
           [(tag,dict(area=area),col,m) for tag,area,col,m in AREAS],
           'a   Replacing totals with peaks',(-8.5,7.))
    paired(b,q,[(tag,dict(term=k)) for tag,k in [('Earlier','old'),('Totals','total'),
           ('Peaks','peak'),('Totals − earlier','total_vs_old'),('Totals − peaks','total_vs_peak')]],
           [('10″ matches',dict(radius=10),TEAL,'o'),('5″ matches',dict(radius=5),GREY,'s')],
           'b   Adding K on the same northern sky',(-5.,10.5))
    for ax,tag,title in [(c,'north','c   Northern test folds'),(d,'south','d   Southern test folds')]:
        surface(fig,ax,u[(u.fold==-1)&(u.area==tag)],title)
    e.axvspan(0.,1.,color=GREY,alpha=.105)
    for key,col,mark,tag in [('low',BLUE,'o','Low1'),('mid',RUST,'D','Mid')]:
        h=w.groupby(key)['wide'].sum()
        np.testing.assert_allclose(h.sum(),1.,atol=1.e-9)
        e.plot(h.index,h.values,color=col,marker=mark,ms=4.3,label=tag)
    e.set(xlabel='Peak weight',ylabel='Sum of model weights',xlim=(-.58,3.58),ylim=(-.02,.58))
    e.set_title('e   Fitted on ACT north only',loc='left',pad=8)
    e.legend(loc='upper right',borderaxespad=.35)
    paired(f,z,[(tag,dict(base=k,model='wide')) for tag,k in [('Totals','TT'),('Peaks','PP'),
           ('Interpolation','unit'),('Totals + K','K'),('Totals + K, V','KV')]],
           [('ACT south',dict(area='south'),RUST,'D'),('SPT-SZ',dict(area='spt'),TEAL,'o')],
           'f   Transferred mixture vs each baseline',(-5.,9.))
    save(fig,'racs_peak_bands')


if __name__=='__main__':
    run()
