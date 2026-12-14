"""Z46. Integer residues, coordinate reversals and astronomical associations."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup
from .registration_diagnostics import forest

COLORS=LinearSegmentedColormap.from_list('lattice',['#fbf6ed','#a1d6cc',TEAL,INK])
DIVERGE=LinearSegmentedColormap.from_list('lattice2',[RUST,'#faf8f2',TEAL])


def heat(ax,t,value,title,low,high,fmt=',.0f',signed=False,axes='aligned'):
    z=t.pivot(index='y',columns='x',values=value).to_numpy()
    if z.shape!=(3,3):
        raise ValueError('missing cells')
    ax.imshow(z,origin='lower',vmin=low,vmax=high,cmap=DIVERGE if signed else COLORS,
              interpolation='nearest')
    for y,x in np.ndindex(3,3):
        h=z[y,x]
        r=(h-low)/(high-low)
        light=abs(r-.5)>.38 if signed else r>.54
        ax.text(x,y,format(h,fmt),ha='center',va='center',color='white' if light else INK,
                fontsize=10.5,fontweight='normal')
    ax.set(xticks=[0,1,2],yticks=[0,1,2])
    ax.set_xlabel('Column class' if axes=='aligned' else 'Column mod 3')
    ax.set_ylabel('Row class' if axes=='aligned' else 'Row mod 3')
    ax.set_title(title,loc='left',pad=10,fontsize=10.8)
    ax.tick_params(length=0,pad=5)
    for spine in ax.spines.values():
        spine.set_visible(False)


def geography():
    fig=plt.figure(figsize=(11.2,7.1))
    top=fig.add_gridspec(1,2,left=.093,right=.98,top=.925,bottom=.59,wspace=.29)
    bottom=fig.add_gridspec(1,3,left=.065,right=.985,top=.423,bottom=.094,wspace=.28)
    t=read('lattice_stripes')
    for j,(k,title,label,pivot) in enumerate([('x','a   Column imbalance','Right ascension   [deg]',10.),
                                        ('y','b   Row imbalance','Declination   [deg]',-5.)]):
        a=fig.add_subplot(top[j])
        z=t[t.axis==k].sort_values('angle')
        a.axhline(0.,lw=.8,c=GREY)
        a.axvline(pivot,lw=1.1,c=GREY,ls='--')
        for cond,color in [(z.imbalance>0.,TEAL),(z.imbalance<=0.,RUST)]:
            q=z[cond]
            a.errorbar(q.angle,q.imbalance,yerr=q.se,fmt='o',c=color,capsize=1.7,lw=1.,ms=4)
        a.set_title(title,loc='left',pad=10)
        a.set(xlabel=label,ylabel='Fraction in 0 minus fraction in 2',ylim=(-.35,.35))
        if j==0:
            a.set_xticks(np.arange(-180,181,60))
    t=read('lattice_cells')
    u=t[(t['mask']=='S')&(t.group=='single')]
    heat(fig.add_subplot(bottom[0]),u[u['mode']=='native'],'count','c   Original counts',2100,8100,axes='native')
    heat(fig.add_subplot(bottom[1]),u[u['mode']=='aligned'],'count','d   Aligned counts',2100,8100)
    t=read('lattice_mixture_cells')
    heat(fig.add_subplot(bottom[2]),t[t.group=='all'],'residual','e   Data minus model',-115.,115.,'+.0f',True)
    save(fig,'lattice_geography')


def associations():
    fig=plt.figure(figsize=(11.2,7.3))
    top=fig.add_gridspec(1,3,left=.064,right=.975,top=.924,bottom=.59,wspace=.29)
    bottom=fig.add_gridspec(1,2,left=.135,right=.976,top=.417,bottom=.098,wspace=.59)
    q=read('lattice_rates')
    x=q[(q['sample']=='corrected_west')&(q.test=='disk40')]
    for j,(key,title,lim,fmt) in enumerate([('fields','a   Western single holes',(800,2500),',.0f'),
             ('excess','b   X-ray excess',(0,410),'.1f'),('rate','c   Excess per hole',(.12,.34),'.3f')]):
        heat(fig.add_subplot(top[j]),x,key,title,*lim,fmt,axes='native')
    t=read('lattice_test')
    rows=[]
    for name,label,col in [('lrg_east','LRG east',TEAL),('lrg_west','LRG west',TEAL),
                           ('elg_east','ELG east',BLUE),('elg_west','ELG west',BLUE)]:
        v=lookup(t,sample=name,test='gaussian')
        rows.append((label,v['diff'],v.se,col))
    forest(fig.add_subplot(bottom[0]),rows,'d   Optical test','A minus B score per thousand')
    t=read('lattice_marks')
    rows=[]
    for name,label in [('disk25','25″'),('disk40','40″'),('disk60','60″'),
                       ('below20','40″, faint'),('above20','40″, bright')]:
        v=lookup(t,sample='corrected_west',mark=name,selection='all',width=6.,offset=0.)
        rows.append((label,v.periodic,v.periodic_se,RUST if name.startswith('disk') else BLUE))
    forest(fig.add_subplot(bottom[1]),rows,'e   X-ray modulation','Signed response per thousand')
    save(fig,'lattice_matches')


if __name__=='__main__':
    geography()
    associations()
