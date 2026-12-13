"""Z26. Conditional shape examples, sky results, controls and transfer."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from . import slice_shape as ss
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY,lookup,legend
from .shell_figures import rows
from .square_figures import interval,SURVEY,TAGS


def examples():
    a=np.array([.05,.09,.21,.39,.61,.79,.91,.95])
    b=np.array([.27,.30,.36,.46,.54,.64,.70,.73])
    alt=np.array([1,5,7,2,3,4,0,6])
    x=np.stack([np.column_stack(pair) for pair in [(b,b[alt]),(a,b[alt]),(a,b[::-1])]])
    np.testing.assert_allclose(x.mean(axis=1),.5)
    uvj=ss.from_positions(x)
    f,axes=plt.subplots(1,3,figsize=(10.55,3.94),sharey=True)
    f.subplots_adjust(left=.07,right=.985,top=.80,bottom=.19,wspace=.2)
    for j,(ax,title) in enumerate(zip(axes,['a   Compact in both','b   Spread in area','c   Change in pairing'])):
        ax.set_aspect('equal')
        ax.set_xlim(0.,1.)
        ax.set_ylim(0.,1.)
        ax.set_xticks([0.,.25,.5,.75,1.],['0','.25','.50','.75','1'])
        ax.set_yticks([0.,.25,.5,.75,1.],['0','.25','.50','.75','1'])
        ax.grid(alpha=.18)
        ax.scatter(*x[j].T,s=49,c=BLUE,ec='white',lw=.8,zorder=4)
        ax.scatter(x[j,:,0],np.zeros(8),marker='|',c=TEAL,s=85,clip_on=False,zorder=5)
        ax.scatter(np.zeros(8),x[j,:,1],marker='_',c=RUST,s=85,clip_on=False,zorder=5)
        ax.set_xlabel('Area fraction  $u$',labelpad=6)
        ax.set_title(title,loc='left',pad=28)
        numbers='     '.join(f'{key} {val:+.2f}' for key,val in zip('UVJ',uvj[j]))
        ax.text(0.,1.048,numbers,transform=ax.transAxes,fontsize=9,color=GREY)
    axes[0].set_ylabel('Radial fraction  $v$',labelpad=7)
    save(f,'slice_examples')


def optical():
    t=read('cylinder_optical')
    f,axes=plt.subplots(1,3,figsize=(11.,4.),sharex=True)
    f.subplots_adjust(left=.08,right=.985,top=.78,bottom=.183,wspace=.28)
    legend(f,SURVEY)
    bins=[3,5,10,20,40]
    for i,(ax,name,title) in enumerate(zip(axes,'UVJ',['a   Angular area','b   Radial distance','c   Pairing'])):
        ax.axhline(0.,c=GREY,lw=.8)
        ax.set_title(title,loc='left',pad=10)
        ax.grid(axis='y',alpha=.13)
        for j,(tag,(_,col,mark)) in enumerate(zip(TAGS,SURVEY)):
            group=t[(t.survey==tag)&(t.term==name)&~((t.lo==3)&(t.hi==np.inf))]
            pos=np.array([bins.index(x) for x in group.lo])
            ax.plot(pos+(j-1)*.07,group['mean'],marker=mark,c=col,ms=5.,lw=1.35,mec='white',mew=.6)
        ax.set_xticks(range(5),['3–4','5–9','10–19','20–39','40+'])
        ax.set_xlabel('Neighbor count',labelpad=7)
        ax.set_ylabel('Mean '+name,labelpad=4)
    save(f,'cylinder_optical')


def signals():
    t=read('cylinder_fits')
    t=t[(t.model=='main')&(t.width==6)]
    f,axes=plt.subplots(1,3,figsize=(11.8,4.1))
    f.subplots_adjust(left=.075,right=.983,top=.756,bottom=.184,wspace=.27)
    legend(f,SURVEY)
    ys=[3.4,1.7,0.]
    for i,(ax,field,title) in enumerate(zip(axes,['y4','cib4','matched3'],
        ['a   Ordinary Compton y','b   CIB-deprojected y','c   ACT cluster match'])):
        for val,key in zip(ys,'UVJ'):
            for j,(tag,(_,col,mark)) in enumerate(zip(TAGS,SURVEY)):
                z=lookup(t,survey=tag,field=field,radius=3. if i==2 else 2.1,term=key)
                interval(ax,val+.32-.32*j,z,col,mark)
        label=r'$10^9\,\Delta y$ per unit' if i<2 else 'Matches per 1,000 per unit'
        rows(ax,ys,list('UVJ'),label,title)
    lo,hi=np.array([ax.get_xlim() for ax in axes[:2]]).T
    for ax in axes[:2]:
        ax.set_xlim(lo.min(),hi.max())
    save(f,'cylinder_signals')


def controls():
    t=read('cylinder_controls')
    t=t[(t.width==6)&(t.place=='act')]
    u=read('cylinder_offset')
    u=u[(u.width==6)&(u['mask']=='usual')&(u.role=='difference')]
    f,(a,b)=plt.subplots(1,2,figsize=(10.9,5.16))
    f.subplots_adjust(left=.19,right=.985,top=.80,bottom=.14,wspace=.19)
    legend(f,SURVEY[:2])
    keys=['main','C','CSW','joint','zero','main','joint']
    notes=['Baseline','Core count','All extra controls','Joint counts','Empty core','Baseline   Δ','Joint counts   Δ']
    y=[7.,6.,5.,4.,3.,1.,0.]
    for ax,key,field,label,title in [(a,'U','y4',r'$10^9\,\Delta y$ per U','a   Compton y at 2.1′'),
                                   (b,'H','any3','Incidence per 1,000 per H','b   ACT cluster within 3′')]:
        for i,(v,case) in enumerate(zip(y,keys)):
            for j,(tag,(_,col,mark)) in enumerate(zip(TAGS[:2],SURVEY[:2])):
                z=lookup(t if i<5 else u,survey=tag,term=key,field=field,
                       **{('case' if i<5 else 'model'):case})
                interval(ax,v+.17-.34*j,z,col,mark)
        ax.axhline(2.,color=GREY,lw=.7,alpha=.42)
        ax.text(.99,1.65,'Center minus shifts',ha='right',va='center',color=GREY,
                transform=ax.get_yaxis_transform(),fontsize=9)
        rows(ax,y,notes if ax is a else ['']*len(y),label,title)
    save(f,'cylinder_controls')


def scales():
    t=read('cylinder_scales')
    t=t[(t.support=='common')&(t.width==6)&(t.place=='act')]
    f,axes=plt.subplots(2,2,figsize=(10.7,6.45),sharex=True,sharey='row')
    f.subplots_adjust(left=.09,right=.975,top=.847,bottom=.155,wspace=.11,hspace=.32)
    legend(f,[('Baseline',BLUE,'o'),('Joint counts',RUST,'s')])
    scale=['R8','base','R16','L12','base','L48','A0','base','A6']
    x=np.array([0.,1.,2.,3.6,4.6,5.6,7.2,8.2,9.2])
    for i,(field,term,label) in enumerate([('y4','U',r'$10^9\,\Delta y$ per RMS of U'),
                     ('any3','H','ACT per 1,000 per RMS of H')]):
        for j,tag in enumerate(TAGS[:2]):
            ax=axes[i,j]
            ax.axhline(0.,c=GREY,lw=.8)
            ax.grid(axis='y',alpha=.12)
            for h,(model,col,mark) in enumerate([('main',BLUE,'o'),('joint',RUST,'s')]):
                for p,s in zip(x,scale):
                    z=lookup(t,survey=tag,term=term,model=model,field=field,variation=s)
                    dy=1000.*student.ppf(.975,z.groups-1)*z.standard_se
                    ax.errorbar(p+.17*(2*h-1),1000.*z.standard,yerr=dy,c=col,fmt=mark,
                                capsize=1.8,lw=1.,ms=4.6,mfc='white' if s=='base' else col)
            ax.axvspan(2.8,6.4,fc=GREY,alpha=.07)
            ax.set_xticks(x,['8','12','16','12','24','48','0′','3′','6′'])
            if j==0:
                ax.set_ylabel(label,labelpad=7)
            if i==0:
                ax.set_title(SURVEY[j][0]+f'    {int(z.n):,} centers',loc='left',pad=11)
            else:
                for p,name in [(1.,'Radius R'),(4.6,'Half-length L'),(8.2,'Inner angle')]:
                    ax.text(p,-.25,name,ha='center',va='top',transform=ax.get_xaxis_transform(),fontsize=10)
    save(f,'cylinder_scales')


def xray():
    t=read('cylinder_xray')
    t=t[(t.term=='H')&(t.width==6)&(t.place=='north')]
    v=read('cylinder_controls')
    v=v[(v.term=='H')&(v.width==6)&(v.place=='north')]
    f,axes=plt.subplots(1,2,figsize=(10.,5.25),sharex=True,sharey=True)
    f.subplots_adjust(left=.24,right=.98,top=.871,bottom=.153,wspace=.17)
    tests=[('any3','main'),('any1p5','main'),('any5','main'),('extent','main'),
           ('best','main'),('photo','main'),('unmatched_z','main'),('shifted','main'),
           ('any3','core'),('any3','joint'),('unit_any3','main')]
    notes=['All within 3′','Within 1.5′','Within 5′','Extent likelihood ≥ 10','Best redshift',
           'Photometric redshift','No best-z match','Shifted by 1°','All extra controls','Joint counts',
           'One unit per system']
    ys=[11.5,10.5,9.5,8.5,7.5,6.5,5.,4.,2.,1.,0.]
    for j,ax in enumerate(axes):
        tag=TAGS[j]
        for i,(y,(field,key)) in enumerate(zip(ys,tests)):
            z=lookup(t,survey=tag,field=field,model=key) if i<9 else lookup(v,survey=tag,field=field,case=key)
            interval(ax,y,z,INK if i==0 else SURVEY[j][1],SURVEY[j][2])
        ax.axhspan(11.,12.,fc=GREY,alpha=.1)
        for p in [5.75,3.]:
            ax.axhline(p,c=GREY,alpha=.35,lw=.6)
        rows(ax,ys,notes,'X-ray incidence per 1,000 per H',
             SURVEY[j][0]+f'    {int(z.n):,} centers')
    save(f,'cylinder_xray')


if __name__=='__main__':
    for plot in [examples,optical,signals,controls,scales,xray]:
        plot()
