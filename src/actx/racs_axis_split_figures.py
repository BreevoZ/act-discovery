"""Z107 and Z108. Predicted axial pattern, residual correlation and spherical response."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize,LinearSegmentedColormap
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .figures import INK
from .microwave_center_figures import canvas
from .racs_pair_axes import transport


def draw(ax,w):
    """Equal-area south polar map. Project tiny axial vectors in the local sky basis."""
    w=w[w.valid]
    lon,lat=w.ra.values,w.dec.values
    ix=(lon//3.).astype(int)+120*np.floor((lat+55.)/2.).astype(int)
    key,ix,n=np.unique(ix,return_inverse=True,return_counts=True)
    ra=(key%120+.5)*3.
    dec=-55.+(key//120+.5)*2.
    v=(w.spin_real.values+1.j*w.spin_imag.values)*transport(ra[ix],dec[ix],lon,lat)
    z=(np.bincount(ix,v.real)+1.j*np.bincount(ix,v.imag))/n
    def project(x,d):
        angle=np.deg2rad(x)
        radius=2.*np.sin(np.deg2rad(d+90.)*.5)
        return np.stack([-radius*np.sin(angle),radius*np.cos(angle)],axis=-1)
    for dd in [-55.,-40.,-25.]:
        line=project(np.arange(361.),dd)
        ax.plot(*line.T,c='#d9e3e8',lw=.75,zorder=-1)
    for rr in np.arange(0,360,30):
        ax.plot(*project(rr,np.array([-55.,-25.])).T,c='#e2e9ed',lw=.65,zorder=-1)
        ax.text(*project(rr,-21.8),f'{rr}°',ha='center',va='center',c=GREY,fontsize=8.)
    x0=project(ra,dec)
    t=np.angle(z)*.5
    theta=np.deg2rad(ra)
    north=np.cos(np.deg2rad(dec+90.)*.5)*np.cos(t)
    east=np.sin(t)/np.cos(np.deg2rad(dec+90.)*.5)
    axis=np.column_stack([-np.sin(theta)*north-np.cos(theta)*east,
                           np.cos(theta)*north-np.sin(theta)*east])
    delta=axis*(.0155/np.linalg.norm(axis,axis=1))[:,None]
    bars=np.stack([x0-delta,x0+delta],axis=1)
    use=n>=3
    cmap=LinearSegmentedColormap.from_list('response',['#d8e6e6','#67b7ae',TEAL,INK])
    layer=LineCollection(bars[use],cmap=cmap,linewidths=1.65,norm=Normalize(0.,1.),capstyle='round')
    layer.set_array(abs(z[use]))
    ax.add_collection(layer)
    ax.set(xlim=(-1.23,1.23),ylim=(-1.23,1.23),aspect='equal')
    ax.set_axis_off()
    ax.text(0.,.15,'South pole',ha='center',color=GREY,fontsize=9.)
    ax.text(0.,-.12,'−55° to −25°',ha='center',color=INK,fontsize=10.)
    ax.annotate('North',xy=(0.,.43),xytext=(0.,.27),ha='center',fontsize=8.6,
                   arrowprops=dict(arrowstyle='->',lw=.8,color=INK))
    bar=ax.inset_axes([.38,.375,.24,.017])
    ax.figure.colorbar(layer,cax=bar,orientation='horizontal',ticks=[0.,.5,1.])
    bar.tick_params(labelsize=7.4,length=2)
    bar.set_title('Coherence',fontsize=8.2,pad=5,fontweight='regular')
    ax.set_title('a   Local direction predicted from other sources',loc='left',pad=9)


def prediction():
    v=read('racs_tile_split_positions')
    q=read('racs_tile_split_main')
    s=read('racs_tile_split_scale')
    fig=plt.figure(figsize=(12.,6.6))
    grid=fig.add_gridspec(2,2,left=.03,right=.968,bottom=.107,top=.92,
                          width_ratios=[1.4,1.],wspace=.34,hspace=.57)
    a=fig.add_subplot(grid[:,0])
    b=fig.add_subplot(grid[0,1])
    c=fig.add_subplot(grid[1,1])
    draw(a,v)
    codes=[('raw','Raw',GREY,'s'),('shared','Shared',RUST,'^'),('pooled','Pooled',BLUE,'d'),
           ('split','Disjoint',TEAL,'o')]
    b.axvline(0.,color=GREY,lw=.8)
    s=s[s.case=='main']
    for j,(key,lab,col,mark) in enumerate(codes):
        r=lookup(q,term=key)
        b.errorbar(r.value,3-j,xerr=[[r.value-r.low],[r.high-r.value]],
                   marker=mark,c=col,capsize=3,ms=6)
        b.annotate(f'{r.value:.4f}',(r.high,3-j),xytext=(7,-3.5),
                   textcoords='offset points',color=col,fontsize=9.3)
        if j:
            c.plot((s.lo+s.hi)*.5,s[key],c=col,marker=mark,ms=5.,label=lab)
    b.set_yticks(np.arange(4)[::-1],[q[1] for q in codes])
    b.tick_params(axis='y',length=0)
    b.spines['left'].set_visible(False)
    b.set(xlim=(-.025,.638),ylim=(-.45,3.45),xlabel='Mean alignment')
    b.set_title('b   Same 74,089 pairs',loc='left',pad=9)
    c.axhline(0.,color=GREY,lw=.8)
    c.set(xlabel='Pair separation   [degrees]',ylabel='Residual alignment',ylim=(-.008,.133))
    c.legend(loc='upper center',ncol=3,columnspacing=.9,handletextpad=.35)
    c.set_title('c   Residual after local correction',loc='left',pad=9)
    save(fig,'racs_axis_split')


def response():
    v=read('racs_tile_window_response')
    m=read('racs_tile_window_matrices')
    z=read('racs_tile_window_harmonic')
    t=read('racs_tile_window_noise')
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.126,right=.976,top=.926,hspace=.59,wspace=.47)
    tags=[('raw','Raw',GREY,'s'),('shared','Shared',RUST,'^'),('pooled','Pooled',BLUE,'d'),
          ('split','Disjoint',TEAL,'o')]
    for ax,lo,hi,ymin,ymax in [(a,0,260,-.23,1.1),(b,240,1000,-.22,.22)]:
        ax.axhline(0.,c=GREY,lw=.7)
        for term,label,col,mark in tags:
            ax.plot(v.ell,v[term],color=col,label=label,lw=1.6,
                      ls='--' if term=='raw' else '-')
            s=z[z.kind==term]
            ax.plot(s.ell,s.measured,c=col,marker=mark,ls='none',ms=5.)
        ax.set(xlim=(lo,hi),ylim=(ymin,ymax),xlabel='Multipole ℓ',ylabel='Response')
    a.set_title('a   Additive sky signal',loc='left',pad=9)
    a.legend(loc='upper right',ncol=2,fontsize=9.,columnspacing=.8)
    b.set_title('b   Smaller angular scales',loc='left',pad=9)
    c.axvline(0.,c=GREY,lw=.7)
    for j,(term,label,col,mark) in enumerate(tags):
        r=lookup(t,kind=term)
        c.errorbar(r.value,3-j,xerr=[[r.value-r.low],[r.high-r.value]],c=col,marker=mark,
                  ms=5.,capsize=2.8)
        h=lookup(m,kind=term)
        c.plot(h.trace,3-j,marker='|',c=INK,ms=15.,mew=1.15)
    c.set_yticks(np.arange(4)[::-1],[q[1] for q in tags])
    c.set(xlabel='Correlation in random skies',ylim=(-.48,3.48))
    c.spines['left'].set_visible(False)
    c.tick_params(axis='y',length=0)
    c.set_title('c   Shared reference noise',loc='left',pad=9)
    for term,label,col,mark in tags:
        h=z[z.kind==term]
        d.plot(h.ell,1.e9*h.delta,c=col,marker=mark,ms=5.,lw=1.1)
    d.axhline(0.,c=GREY,lw=.7)
    d.set(xlabel='Multipole ℓ',ylabel='Measured less predicted   [10⁻⁹]')
    d.set_title('d   Harmonic injection error',loc='left',pad=9)
    save(fig,'racs_axis_window')


if __name__=='__main__':
    prediction()
    response()
