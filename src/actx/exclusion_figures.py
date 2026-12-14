"""Z44. Native ACT pixels, set-cover witnesses and sensitivity to radius and rounding."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch,Ellipse
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
from . import exclusion_decode as d,exclusion_verify as v,exclusion_radius as r
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,lookup

PALE='#c5e4de'
LIGHT='#eef3f5'
OCHRE='#eba649'


def diagram(a,tab,code,mark,cid,title):
    """Recreate a small window from all legal sites in a tabulated component."""
    q=tab[(tab['mask']=='S')&(tab.component==cid)]
    assert np.all(q.nominal==3)
    k=q.x.to_numpy()
    t=q.y.to_numpy()
    grid=r.GRID
    y0=(t.min()+t.max())*.5
    x0=(k.min()+k.max())*.5
    cv=np.cos(grid.latitude(y0))
    dy=.5
    dx=dy*cv
    width=int(np.ceil(3.2/dx))
    X=np.arange(k.min()-width,k.max()+width+1)
    Y=np.arange(t.min()-6,t.max()+7)
    dist=r.distance(grid,t[:,None,None],Y[None,:,None]-t[:,None,None],X-k[:,None,None])
    inside=dist<5.94
    need=q['private'].values>0
    count=inside.sum(axis=0)
    shape=np.where(count==1,2,np.where(count>0,1,0))
    uncovered=(count>0)&~inside[need].any(axis=0)
    shape[uncovered]=3
    chosen=np.isin(code,t*d.NX+k)
    c=code[chosen].astype(int)
    my,mx=np.divmod(mark[chosen].astype(int),d.NX)
    loc=np.isin(t*d.NX+k,c)
    assert np.array_equal(inside[loc].any(axis=0),count>0) and need.sum()<=len(c)
    to_x=lambda z:(z-x0)*dx
    to_y=lambda z:(z-y0)*dy
    a.pcolormesh(to_x(np.r_[X,X[-1]+1]-.5),to_y(np.r_[Y,Y[-1]+1]-.5),shape,
            vmin=0,vmax=3,cmap=ListedColormap([LIGHT,PALE,'#65b7a9',OCHRE]),
            edgecolors='white',linewidth=.55)
    for y,x in zip(t[loc],k[loc]):
        a.add_patch(Ellipse((to_x(x),to_y(y)),5.94*cv/np.cos(grid.latitude(y)),5.94,
                    ec=INK,fc='none',lw=1.,alpha=.76))
    for use,marker,size,face in [(~need,'o',29,'white'),(need,'X',55,INK)]:
        a.scatter(to_x(k[use]),to_y(t[use]),s=size,c=face,marker=marker,edgecolor=INK,lw=.9,zorder=3)
    a.scatter(to_x(mx),to_y(my),s=26,marker='D',facecolor=RUST,edgecolor='white',lw=.65,zorder=4)
    iy,ix=np.where(uncovered)
    if len(ix):
        a.scatter(to_x(X[ix]),to_y(Y[iy]),s=104,marker='s',facecolor='none',edgecolor=OCHRE,lw=1.9,zorder=4)
    a.set_aspect('equal')
    a.set_title(title,loc='left',pad=9)
    a.set_xlabel('Column offset   [arcmin]')
    a.set_yticks([-3,-1.5,0,1.5,3])
    a.set_xlim(to_x(X[0]-.5),to_x(X[-1]+.5))
    a.set_ylim(-4.25,4.25)
    a.set_facecolor(LIGHT)
    a.text(.5,-.29,f'S {cid}     {need.sum()} required     {len(c)} minimum',
            transform=a.transAxes,fontsize=9.,ha='center',color=GREY)


def pixels():
    tab=read('exclusion_sites')
    code=np.load(d.PATH,allow_pickle=False)
    marked=np.load(v.PROOF,allow_pickle=False)
    fig,axes=plt.subplots(1,3,figsize=(11.8,4.9),gridspec_kw={'width_ratios':[1.,1.05,1.59]})
    fig.subplots_adjust(left=.068,right=.986,bottom=.205,top=.78,wspace=.21)
    for a,cid,name in zip(axes,[13847,29600,920],
           ['a   A single exclusion','b   An optional center','c   Two ways to fill the last pixel']):
        diagram(a,tab,code,marked,cid,name)
    axes[0].set_ylabel('Row offset   [arcmin]')
    h=[Patch(fc=fc,label=key) for fc,key in [('#65b7a9','One candidate'),(PALE,'Multiple candidates'),
         (OCHRE,'Still uncovered')]]
    h+=[Line2D([],[],marker=m,ls='none',markeredgecolor=col,markerfacecolor=face,
         label=k,ms=6) for m,col,face,k in [('X',INK,INK,'Required site'),('o',INK,'white','Other site'),
                   ('D',RUST,RUST,'Lower bound pixel')]]
    fig.legend(handles=h,loc='upper center',bbox_to_anchor=(.52,.984),ncol=len(h),fontsize=9.,
        columnspacing=1.5,handlelength=1.3,handletextpad=.5)
    save(fig,'exclusion_pixels')


def pressure():
    fig=plt.figure(figsize=(11.9,6.45))
    spec=fig.add_gridspec(2,2,width_ratios=[1.29,1],height_ratios=[1.,.9],
              top=.89,left=.073,right=.98,bottom=.105,wspace=.37,hspace=.61)
    a=fig.add_subplot(spec[0,0])
    b=fig.add_subplot(spec[1,0])
    c=fig.add_subplot(spec[:,1])
    scale=read('exclusion_scale')
    chain=read('exclusion_chain')
    for j,(name,col) in enumerate([('S',TEAL),('I',RUST)]):
        q=lookup(scale,mask=name)
        offset=1-j
        a.barh(offset,q.small,height=.45,color=LIGHT)
        for h in chain[chain['mask']==name].itertuples():
            a.barh(offset,h.high-h.low,left=h.low,color=col,alpha=[.93,.58][h.step%2],height=.45)
        a.plot([q.lower,q.lower],[offset-.31,offset+.31],lw=2.,color=INK)
        a.barh(offset,1.03-q.upper,left=q.upper,color=GREY,height=.45,alpha=.55)
        a.text(.5,offset,'Excluded by individual pixels',ha='center',va='center',
               color='white',weight='bold',size=9)
        a.text(.5*q.small,offset,'Small',ha='center',va='center',size=8.3)
        b.plot((np.array([q.lower,q.upper])-.99)*1.e6,[offset]*2,lw=3.5,c=col,solid_capstyle='butt')
        for f,face in [(q.lower,'white'),(q.upper,col)]:
            b.plot((f-.99)*1.e6,offset,'o',mec=col,mfc=face,ms=7,mew=1.4)
    b.axvline(0.,color=GREY,ls=':',lw=1.3,zorder=-1)
    b.axvspan((scale.lower.max()-.99)*1.e6,(scale.upper.min()-.99)*1.e6,color=GREY,lw=0.,alpha=.14)
    for ax in (a,b):
        ax.set(yticks=[1,0],yticklabels=['S','I'],ylim=(-.6,1.6))
        ax.spines['left'].set_visible(False)
        ax.tick_params(axis='y',length=0)
    a.set(xlim=(0.,1.03),xlabel='Scale factor relative to nominal radii')
    b.set(xlim=(-.75,4.),xticks=[-.5,0.,1.,2.,3.,4.],xlabel='Difference from 0.99   [millionths]')
    a.set_title('a   Constraints across positive scales',loc='left',pad=10)
    b.set_title('b   Scales attaining the minimum counts',loc='left',pad=10)
    data=read('exclusion_injection').query("trial=='snapped'")
    keys=['one','pair_5','pair_3','pair_1','pair_0.2','repeat','crowd','small','small_pair','large','exposed','embedded']
    labels=['One','5′ pair','3′ pair','1′ pair','12″ pair','Coincident','Crowded','6′ alone','6′ pair','10′ alone','Exposed','Hidden']
    y=np.arange(len(keys))[::-1]
    for yi,k in zip(y,keys):
        q=lookup(data,field=k)
        col=TEAL if q['mask']=='S' else RUST
        for value,color in [(1.,LIGHT),(q.distinct_grid/q.inputs,'#b5c3cc'),(q.required/q.inputs,col)]:
            c.barh(yi,value*100.,height=.62,color=color)
        c.text(q.required/q.inputs*100.-1.6,yi,f'{q.required/q.inputs*100.:.1f}',ha='right',va='center',
               color='white',fontsize=8.6,weight='bold')
    c.axhline(4.5,color=GREY,alpha=.7,lw=.7)
    c.set(xlim=(0,101),ylim=(-.6,len(keys)-.4),xticks=np.arange(0,101,20),yticks=y,
          yticklabels=labels,xlabel='Required sites per 100 inputs')
    c.tick_params(axis='y',length=0)
    c.spines['left'].set_visible(False)
    c.set_title('c   Simulated inputs after rounding',loc='left',pad=16)
    c.legend(handles=[Patch(fc='#b5c3cc',label='Optional site'),Patch(fc=LIGHT,label='Repeated site')],
        loc='upper center',bbox_to_anchor=(.5,-.115),ncol=2,fontsize=8.6)
    save(fig,'exclusion_scale')


if __name__=='__main__':
    pixels()
    pressure()
