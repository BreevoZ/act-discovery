"""Z41d. Location and scale sensitivity of a feature found in a tag sweep."""
import matplotlib.pyplot as plt
import numpy as np
from .completeness_figures import read,save,INK,TEAL,RUST,GREY,legend
from .coverage_figures import horizontal,cross,stamp


def even():
    fig=plt.figure(figsize=(11.7,6.55))
    grid=fig.add_gridspec(2,2,left=.092,right=.98,top=.856,bottom=.104,hspace=.60,wspace=.35)
    a=fig.add_subplot(grid[0,:])
    b=fig.add_subplot(grid[1,0])
    c=fig.add_subplot(grid[1,1])
    t=read('sweep_symmetry').query(
        "field=='clean' and design=='local' and mode=='even'").sort_values(by='arcmin')
    styles=[('west','73 western regions',RUST,'D'),('complement','98 other regions',TEAL,'o')]
    legend(fig,[v[1:] for v in styles])
    cross(a,False)
    for area,label,col,marker in styles:
        w=t[t.area==area]
        a.plot(w.arcmin/60.,w.value*1.e3,c=col,marker=marker,lw=1.35,ms=4.8,mec='white',mew=.55)
    a.axvline(4.,color=INK,ls=':',lw=1.)
    a.set(xlim=(1.,7.),xlabel='Absolute shift in right ascension   [degrees]',ylabel='Residual per thousand')
    a.set_title('a   Average over opposite shifts of the tag mask',loc='left',pad=9)
    q=read('sweep_opposite').query("area=='west' and mode=='even'")
    cross(b)
    lab=[str(int(w))+('*' if o else '') for w,o in zip(q.width,q.offset)]
    horizontal(b,lab)
    for j,v in enumerate(q.itertuples()):
        stamp(b,v.value*1000.,len(q)-j-1,v.se*1.e3,v.groups,RUST,'D')
    b.set_title('b   Western residual at 4°',loc='left',pad=9)
    b.set_xlabel('Signed counts per thousand',labelpad=5)
    b.set_ylabel('Width in degrees     * shifted grid')
    u=read('sweep_cells').query("area=='west'")
    cross(c)
    cross(c,False)
    c.scatter(u.left_term*1.e6,u.right_term*1.e6,color=RUST,s=32,marker='D',lw=.55,
              edgecolor='white',zorder=4)
    c.set_xlabel('−4° contribution per million',labelpad=5)
    c.set_ylabel('+4° contribution per million')
    c.set_title('c   Contributions of individual western areas',loc='left',pad=9)
    save(fig,'sweep_opposite')


if __name__=='__main__':
    even()
