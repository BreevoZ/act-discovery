"""Z38. Separate selection losses, sample composition and geographic sensitivity."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from .completeness_figures import read,save,lookup,BLUE,TEAL,RUST,GREY,INK,legend
from .rank_figures import cross


def stamp(ax,x,y,se,n,color,mark):
    ax.errorbar(x,y,xerr=student.ppf(.975,n-1)*se,fmt=mark,ms=6.3,elinewidth=1.45,
                capsize=2.4,color=color,mec='white',mew=.65,zorder=3)


def horizontal(ax,labels):
    ax.set_yticks(np.arange(len(labels))[::-1],labels)
    ax.tick_params(axis='y',length=0,pad=6)
    ax.spines['left'].set_visible(False)
    ax.set_ylim(-.56,len(labels)-.44)
    for y in range(len(labels)-2,-1,-2):
        ax.axhspan(y-.47,y+.47,lw=0,color=GREY,alpha=.063,zorder=-8)


def allocation():
    supply=read('coverage_support')
    sup=supply[(supply.area=='full')&(supply['list']=='D')]
    t=read('coverage_alignment').query("area=='full' and window=='near_minus_far'")
    fig,(a,b,c)=plt.subplots(1,3,figsize=(12.8,4.45),gridspec_kw={'width_ratios':[.82,1.,1.]})
    fig.subplots_adjust(left=.134,right=.983,top=.772,bottom=.17,wspace=.18)
    styles=[('first_','Applied first',BLUE,'o'),('share_','Average over orders',INK,'D'),
            ('last_','Applied last',RUST,'s')]
    legend(fig,[x[1:] for x in styles])
    rows=[('F','Footprint'),('I','Inpainted'),('S','Subtracted'),('strict','All three')]
    horizontal(a,[label for _,label in rows])
    for ax in [b,c]:
        horizontal(ax,['']*len(rows))
        cross(ax)
    for y,(key,_) in enumerate(rows[::-1]):
        x=100.*lookup(sup,design=key).fraction
        a.barh(y,x,height=.42,color=TEAL if key!='strict' else INK)
        a.text(x+3.,y,f'{x:.1f}',color=INK,va='center',size=9.3)
        for j,(name,label,col,symbol) in enumerate(styles):
            if key=='strict' and j!=1:
                continue
            design='change' if key=='strict' else name+key
            for ax,f in [(b,'matched'),(c,'y4')]:
                r=lookup(t,design=design,field=f)
                stamp(ax,r.value*1000.,y+(1-j)*.257,r.se*1000.,188,col,symbol)
    a.set(xlim=(0.,126.),xticks=[0.,25.,50.,75.,100.],xlabel='Real anchor weight kept   [%]')
    b.set_xlabel('Change in counts per thousand')
    c.set_xlabel(r'Change in $y$   [$10^{-9}$]')
    for ax,title in [(a,'a   Each cut alone'),(b,'b   ACT cluster response'),(c,'c   Ordinary y response')]:
        ax.set_title(title,loc='left',pad=11)
    save(fig,'coverage_gate')


def population():
    t=read('coverage_alignment').query("window=='near_minus_far'")
    styles=[('change','Strict minus original',INK,'D'),('mix_compose','Composition',BLUE,'o'),
            ('local_compose','Within strata',RUST,'s')]
    fig,(a,b)=plt.subplots(1,2,figsize=(11.2,5.3),gridspec_kw={'width_ratios':[1.,.87]})
    fig.subplots_adjust(left=.185,right=.982,top=.81,bottom=.152,wspace=.34)
    legend(fig,[r[1:] for r in styles])
    rows=[('full','matched','ACT compatible'),('full','act_near','Near a source mask'),
          ('full','act_clear','Away from masks'),('full','other','ACT incompatible'),
          ('west','matched','ACT in west'),('west','xmatch','eRASS1 in west')]
    for ax,data in [(a,rows),(b,[('full','y4','Ordinary'),('full','cib4','CIB cut'),
                               ('west','y4','West'),('west','cib4','West, CIB cut')])]:
        horizontal(ax,[label for _,_,label in data])
        cross(ax)
        for y,(area,key,label) in enumerate(data[::-1]):
            for k,(name,_,col,mark) in enumerate(styles):
                r=lookup(t,design=name,area=area,field=key)
                stamp(ax,r.value*1.e3,y+(1-k)*.235,r.se*1.e3,188 if area=='full' else 82,col,mark)
    a.axhline(1.5,c=GREY,lw=1.,alpha=.6)
    b.axhline(1.5,c=GREY,lw=1.,alpha=.6)
    a.set_title('a   Catalog detections',loc='left',pad=10)
    b.set_title('b   Compton y',loc='left',pad=10)
    a.set_xlabel('Change in counts per thousand',labelpad=6)
    b.set_xlabel(r'Change in $y$   [$10^{-9}$]',labelpad=6)
    save(fig,'coverage_composition')


def geography():
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle
    from matplotlib.colors import LinearSegmentedColormap
    t=read('coverage_influence').query(
        "area=='full' and design=='local_compose' and field=='act_near' and width==6")
    q=read('coverage_primary').query("area=='full' and design=='local_compose' and field=='act_near'")
    u=read('coverage_bootstrap').query("area=='full' and design=='local_compose' and field=='act_near'")
    fig=plt.figure(figsize=(11.75,6.84))
    grid=fig.add_gridspec(2,2,height_ratios=[.63,1.],left=.094,right=.975,top=.92,
                          bottom=.103,wspace=.31,hspace=.66)
    a=fig.add_subplot(grid[0,:])
    b=fig.add_subplot(grid[1,0])
    c=fig.add_subplot(grid[1,1])
    boxes=[]
    for block in t.cell.values:
        lat=6*(block//1000)-90
        dx=360./np.rint(60.*np.cos(np.deg2rad(lat+3.)))
        x=((block%1000)*dx+72.)%360.-72.
        boxes.append(Rectangle((x,lat),dx,6.))
    cmap=LinearSegmentedColormap.from_list('coverage',[RUST,'#f6f1e8',BLUE])
    patches=PatchCollection(boxes,edgecolor='white',lw=.33,cmap=cmap)
    patches.set_array(t.score.values*1.e6)
    patches.set_clim(-115.,115.)
    a.add_collection(patches)
    a.set_facecolor('#e4e9eb')
    a.set(xlim=(285.,-66.),ylim=(-19.,19.),ylabel='Dec  [°]',yticks=[-12,0,12])
    ticks=np.arange(-60,271,30)
    a.set_xticks(ticks,np.asarray(ticks%360,dtype=str))
    a.set_xlabel('Right ascension   [°]')
    cb=fig.colorbar(patches,ax=a,pad=.018,fraction=.055,aspect=14)
    cb.ax.tick_params(labelsize=8.75)
    a.set_title('a   Regional influence on the within-stratum change near source masks   [counts per million]',
                loc='left',pad=10)
    x=np.arange(len(q))
    for y,name,col,mark in [(u.se,'Linear estimate',BLUE,'o'),(u.jackknife,'Deletion',TEAL,'D'),
                            (u.boot_se,'Bootstrap',RUST,'s')]:
        offset={'o':-.16,'D':0.,'s':.16}[mark]
        b.plot(x+offset,y*1.e3,marker=mark,ms=6.,ls='none',color=col,label=name,
               mec='white',mew=.55)
    b.set(ylabel='SE per thousand',ylim=(.225,.55))
    b.legend(loc='upper left')
    c.axhline(.05,color=GREY,lw=1.3,ls='--')
    c.text(-.22,.077,'5% level',color=INK,size=8.9)
    c.plot(x,q.holm,color=INK,lw=1.3,marker='o',ms=5,mec='white',mew=.6)
    c.set_yscale('log')
    c.set(ylabel='Holm-adjusted p',ylim=(1.e-5,.32))
    for ax,title in [(b,'b   Error grows with region size'),(c,'c   Evidence weakens in large regions')]:
        for xt in [1.,5.]:
            ax.axvspan(xt-.47,xt+1.47,alpha=.08,color=GREY,lw=0,zorder=-9)
        ax.set_title(title,loc='left',pad=9)
        ax.set_xticks(x)
        ax.set(xlim=(-.55,8.55),xlabel='Region width   [degrees]     * shifted grid')
        ax.set_xticklabels([str(int(w))+('*' if o else '') for w,o in zip(q.width,q.offset)])
        ax.grid(axis='y',alpha=.09)
    save(fig,'coverage_geography')


if __name__=='__main__':
    allocation()
    population()
    geography()
