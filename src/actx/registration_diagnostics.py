"""Z45c-e. Directions, transfer tests, sky support and absolute phases."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup


def forest(ax,items,heading,xlabel,scale=1000.):
    ax.axvline(0.,color=GREY,lw=1.,zorder=0)
    pos=np.arange(len(items))[::-1]
    for y,(_,v,e,k) in zip(pos,items):
        ax.errorbar(v*scale,y,xerr=1.96*e*scale,fmt='o',c=k,ms=5.4,elinewidth=1.65,capsize=2)
    ax.set_yticks(pos,[k[0] for k in items],fontsize=9.6)
    ax.set_ylim(-.63,len(items)-.37)
    ax.set_title(heading,loc='left',pad=10)
    ax.set_xlabel(xlabel,labelpad=6)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=2)


def transfer():
    fig,(top,bottom)=plt.subplots(2,2,figsize=(11.,7.4))
    fig.subplots_adjust(left=.095,right=.979,top=.934,bottom=.095,hspace=.53,wspace=.55)
    a,b=top
    c,d=bottom
    q=read('astrometry_mode')
    z=q[q.group.str.startswith('lat')]
    x=z.group.str.slice(3).astype(int)+5
    a.axhline(15.,color=GREY,ls='--',lw=1.)
    for k,se,label,color,xoff,mark in [('dec_north','se_n','North',TEAL,-1.,'o'),
                                      ('ra_west','se_w','West in RA',RUST,1.,'s')]:
        a.errorbar(x+xoff,z[k],yerr=1.96*z[se],fmt=mark+'-',c=color,capsize=2,lw=1.,label=label)
    a.set(xlabel='Declination   [deg]',ylabel='Displacement   [arcsec]',ylim=(8.,20.))
    a.legend(loc='lower left',ncol=2,fontsize=9)
    a.set_title('a   X-ray peak relative to ACT holes',loc='left',pad=10)
    q=read('astrometry_direct')
    z=q[(q['sample']=='all')&(q.tag=='lrg')&(q.radius==15.)&(q.low> -90)]
    b.axhline(0.,color=GREY,ls='--',lw=1.)
    for k,col,dx,label in [('corrected',TEAL,-.65,'Corrected'),('raw',RUST,.65,'Raw')]:
        h=z[z.position==k]
        b.errorbar(h.low+5+dx,h.n,yerr=1.96*h.n_se,c=col,fmt='o',capsize=2,label=label)
    b.set(xlabel='Declination   [deg]',ylabel='North offset   [arcsec]',ylim=(-2.7,4.),xticks=[-15,-5,5,15])
    b.legend(ncol=2,fontsize=9,loc='upper left')
    b.set_title('b   X-ray minus DESI without ACT',loc='left',pad=10)
    rows=[]
    t=read('astrometry_cv')
    for label,kind in [('Both axes','both'),('Row only','row'),('Column only','column')]:
        h=lookup(t,case='main',sample='all',model=kind)
        rows.append((label,h.change,h.se,TEAL))
    t=read('astrometry_overlap_transfer')
    for label,key in [('I, same single','same_simple'),('I, remainder','other')]:
        h=lookup(t,group=key)
        rows.append((label,h.gain,h.se,RUST))
    forest(c,rows,'c   X-ray prediction','Score change per thousand')
    t=read('astrometry_transfer_test')
    rows=[]
    for label,key in [('LRG east','lrg_east'),('LRG west','lrg_west'),('ELG east','elg_east'),('ELG west','elg_west')]:
        h=lookup(t,sample=key,ref='uniform')
        rows.append((label,h.gain,h.se,TEAL if key.startswith('lrg') else BLUE))
    forest(d,rows,'d   Transfer to DESI','Score change per thousand')
    save(fig,'registration_geography')


def phase():
    fig=plt.figure(figsize=(10.8,7.25))
    grid=fig.add_gridspec(2,2,top=.935,left=.116,bottom=.096,right=.977,hspace=.53,wspace=.39)
    a,b,c,d=[fig.add_subplot(k) for k in grid]
    t=read('astrometry_phase')
    rows=[]
    for label,test,stat in [('Horizontal','main','horizontal'),('Vertical','main','vertical'),
          ('Both','main','both'),('Sine','main','sine'),('≥ 20 counts','bright','both'),
          ('< 20 counts','faint','both')]:
        q=lookup(t,sample='corrected',test=test,statistic=stat)
        rows.append((label,q.value,q.se,RUST if stat=='sine' else TEAL))
    forest(a,rows,'a   X-ray alignment','Phase contrast',1.)
    t=read('astrometry_phase_injection')
    b.axhline(0.,color=GREY,lw=1.)
    q=lookup(read('astrometry_phase_test'),sample='corrected')
    b.axhspan(q.low,q.high,color=TEAL,alpha=.15,label='Data, 95%')
    for key,label,col,mark in [('floor','Truncation',TEAL,'o'),('round','Rounding',RUST,'s')]:
        z=t[(t.half==60)&(t.method==key)]
        b.plot(z.sigma,z.effect,mark+'-',c=col,label=label,ms=5)
    b.set(xlabel='Position scatter   [arcsec]',ylabel='Phase contrast',xticks=[3,6,10,14],ylim=(-.71,.72))
    b.legend(loc='upper right',ncol=1,fontsize=8.7,frameon=True)
    b.set_title('b   Two measurements of one source',loc='left',pad=10)
    t=read('astrometry_lattice')
    for ax,key,title in [(c,'S','c   Single subtraction holes'),(d,'I','d   Single inpainting holes')]:
        for col,tag,label,dx in [(TEAL,'x','Column',-.13),(RUST,'y','Row',.13)]:
            h=t[(t['mask']==key)&(t.coordinate==tag)]
            ax.vlines(h.period+dx,0.,h.stat,color=col,lw=1.3)
            ax.plot(h.period+dx,h.stat,'o',color=col,ms=3.7,label=label)
        ax.legend(loc='upper right',fontsize=9,ncol=2)
        ax.set(xlabel='Trial period   [pixels]',ylabel='Normalized amplitude',xticks=[3,8,14,20,26,32],
               ylim=(0,15.2 if key=='S' else 4.5),xlim=(1,33))
        ax.set_title(title,loc='left',pad=10)
    save(fig,'registration_phase')


if __name__=='__main__':
    transfer()
    phase()
