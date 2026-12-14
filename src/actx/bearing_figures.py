"""Z40. Uniform bearing conditional on observed separation in the ACT footprint."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from . import bearing_caps as g
from .completeness_figures import read,save,lookup,BLUE,TEAL,RUST,GREY,INK,legend
from .coverage_figures import stamp,horizontal,cross

STYLES=[('observed','Measured',INK,'D'),('predicted','Angular prediction',TEAL,'o'),
        ('residual','Difference',RUST,'s')]


def example(a):
    # An explicitly illustrative four-pixel science mask in the equatorial plane.
    loc=np.array([[10.,6.],[12.,5.],[-12.,-6.],[2.,-15.]])
    mask=np.zeros((121,121),np.uint8)
    x,y=np.rint(60+2.*loc.T).astype(int)
    mask[y,x]=1
    size=14.
    phi=.45
    val,hit=g.integrate(mask,-60*g.STEP,[[60,60,size*g.mt.c.ARCMIN,phi]])
    t=np.linspace(-np.pi,np.pi,1601)
    v=np.array([np.cos(t),np.sin(t)]).T
    qs=np.column_stack([np.tile([60.,60.,size*g.mt.c.ARCMIN],(len(t),1)),t])
    _,flags=g.integrate(mask,-60*g.STEP,qs)
    assert abs(flags[:,0].mean()-val[0,0])<.002 and hit[0,0]
    for i,j in loc:
        a.add_patch(Circle((i,j),5.,fc='#f3d6c9',ec='none',zorder=-3))
        a.scatter(i,j,marker='s',s=12,c=RUST,zorder=-1)
    a.plot(*(size*v).T,color=BLUE,lw=2.2)
    a.plot(*np.where(flags[:,:1],size*v,np.nan).T,color=RUST,lw=3.8)
    dx,dy=size*np.array([np.cos(phi),np.sin(phi)])
    a.plot([0.,dx],[0.,dy],color=GREY,ls=':',lw=1.55)
    a.plot(0.,0.,'o',c=INK,ms=6.)
    a.plot(dx,dy,'D',c=INK,ms=7.8,mec='white',mew=1.)
    a.text(0.,-2.1,'Anchor',ha='center',va='top',size=9.6)
    a.annotate('Detection',xy=(dx,dy+.85),xytext=(11.,15.7),ha='center',
               arrowprops=dict(arrowstyle='-',lw=1.,color=GREY),size=9.6)
    a.annotate('Tagged arc',xy=(-13.,-5.),xytext=(-15.,-16.2),ha='center',color=RUST,
               arrowprops=dict(arrowstyle='-',lw=1.,color=RUST),size=9.6)
    a.set_xlabel(f'Tag at this bearing = 1     Angular mean = {val[0,0]:.3f}',labelpad=5,size=10.2)
    a.set(aspect='equal',xlim=(-21.,21.),ylim=(-20.3,19.),xticks=[],yticks=[])
    a.spines[['bottom','left']].set_visible(False)


def plot():
    t=read('circle_fields').query("design=='local'")
    fig,(a,b)=plt.subplots(1,2,figsize=(11.5,5.04),gridspec_kw={'width_ratios':[.9,1.12]})
    fig.subplots_adjust(left=.034,right=.976,bottom=.148,top=.82,wspace=.55)
    legend(fig,[v[1:] for v in STYLES])
    example(a)
    rows=[('full','matched','same_zero',2,'Original aligned'),
         ('full','matched','coupling_zero',2,'Original interaction'),
         ('full','matched','coupling_moved',2,'Displaced interaction'),
         ('full','matched','coupling_moved',0,'Near pairs only'),
         ('full','matched','coupling_moved',1,'Far pairs only'),
         ('full','other','coupling_moved',2,'Incompatible'),
         ('west','xmatch','coupling_moved',2,'eRASS1 west')]
    horizontal(b,[r[-1] for r in rows])
    cross(b)
    for y,(area,key,proj,i,label) in enumerate(rows[::-1]):
        window=['near','far','near_minus_far'][i]
        for j,(part,_,color,mark) in enumerate(STYLES):
            r=lookup(t,area=area,field=key,projection=proj,window=window,part=part)
            stamp(b,r.value*1.e3,y+(1-j)*.225,r.se*1.e3,r.groups,color,mark)
    b.axhline(.5,color=GREY,lw=.6)
    b.set_xlabel('Signed counts per thousand',labelpad=6)
    a.set_title('a   One circle in an example mask',loc='left',pad=10)
    b.set_title('b   Changing coverage at fixed separations',loc='left',pad=10)
    save(fig,'circle_bearing')


def intervals():
    fig,(a,b)=plt.subplots(1,2,figsize=(11.35,5.15),gridspec_kw={'width_ratios':[1.,1.]})
    fig.subplots_adjust(left=.089,right=.971,top=.835,bottom=.16,wspace=.29)
    t=read('circle_angles').query(
        "design=='local' and projection=='coupling_moved' and area=='full' and field=='matched'")
    cross(a,False)
    for i,(key,label,c,m) in enumerate(STYLES):
        p=t[t.part==key]
        assert len(p)==5
        a.errorbar(np.arange(5)+(i-1)*.18,p.value*1000.,yerr=1.974*p.se*1.e3,
                   c=c,fmt=m,ms=6.5,elinewidth=1.35,capsize=2.6,mec='white',mew=.75)
    a.set_xticks(range(5),['3–5','5–8','8–12','12–18','≥18'])
    a.set_xlabel('Separation between anchor and detection   [arcmin]',labelpad=7)
    a.set_ylabel('Signed counts per thousand')
    a.set_title('a   Displaced interaction by separation',loc='left',pad=12)
    t=read('circle_ratios').query("field=='matched'")
    b.axvspan(.8,1.2,color=TEAL,alpha=.075,lw=0)
    b.axvline(1.,c=GREY,ls='--',lw=1.25,zorder=-3)
    for xt in [.8,1.2]:
        b.axvline(xt,c=TEAL,lw=.7,alpha=.5)
    lab=[str(int(w))+('*' if o else '') for w,o in zip(t.width,t.offset)]
    horizontal(b,lab)
    for i,(_,r) in enumerate(t.iterrows()):
        color=INK if not i else BLUE
        b.errorbar(r.ratio,len(t)-1-i,xerr=[[r.ratio-r.left],[r.right-r.ratio]],fmt='D',
             ms=6,color=color,elinewidth=1.45,capsize=2.4,mec='white',mew=.7)
    b.set_xlim(.725,1.3)
    b.set_xlabel('Predicted / measured',labelpad=7)
    b.set_title('b   Relative amplitude by region size',loc='left',pad=12)
    b.set_ylabel('Width in degrees     * shifted grid')
    legend(fig,[v[1:] for v in STYLES])
    save(fig,'circle_accuracy')


def extremes():
    q=read('circle_sensitivity').query("key==909")
    u=read('circle_student').query("choice=='largest_t'")
    z=read('circle_family').query("kind=='normal' and width>=24")
    fig,(a,b)=plt.subplots(1,2,figsize=(11.1,4.67),gridspec_kw={'width_ratios':[1.13,1.]})
    fig.subplots_adjust(left=.084,right=.974,top=.862,bottom=.159,wspace=.26)
    grid=[str(int(i))+('*' if j else '') for i,j in zip(q.width,q.offset)]
    xx=np.arange(len(grid))
    for t,l,c,mk,dx in [(q.se,'Linearized',BLUE,'o',-.17),(q.jack,'Deletion',TEAL,'s',0.),
                        (q.raw_norm,'Norm of raw contributions',RUST,'D',.17)]:
        a.plot(xx+dx,t*1000.,color=c,marker=mk,mec='white',mew=.55,
               ls='none',ms=6,label=l)
    a.axvspan(6.55,7.45,color=GREY,alpha=.105,lw=0,zorder=-4)
    a.set_xticks(xx,grid)
    a.set(ylabel='Scale   [signed counts per thousand]',ylim=(0.,.55))
    a.set_title('a   Western ACT diagnostic',loc='left',pad=10)
    a.legend(loc='upper left')
    xx=np.arange(len(u))
    b.plot(xx-.13,z.q95,marker='s',color=BLUE,label='Fixed scale, Gaussian 95th percentile',ls='none')
    b.plot(xx,u.q95_max,marker='D',color=RUST,label='Refitted signs, 95th percentile',ls='none')
    b.plot(xx+.13,u.maximum,marker='o',color=INK,label='Measured maximum',ls='none')
    b.set_xticks(xx,grid[-4:])
    b.set_ylabel(r'Maximum $|t|$ over 1,816 comparisons')
    b.set_title('b   Reference scale for the largest discrepancy',loc='left',pad=10)
    b.set_ylim(0.,max(u.q95_max.max(),u.maximum.max())*1.52)
    b.legend(loc='upper left')
    for ax in [a,b]:
        ax.set_xlabel('Region width in degrees     * shifted grid',labelpad=6)
        ax.grid(axis='y',alpha=.12)
    save(fig,'circle_extreme')


if __name__=='__main__':
    plot()
    intervals()
    extremes()
