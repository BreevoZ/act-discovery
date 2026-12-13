"""Z25. Label fits, slope mixing, cluster localization and direct pair weights."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY,lookup,legend
from .rank_figures import cross
from .shell_figures import rows

TAGS=['lrg','cmass','elg']
NAMES=['DESI LRG','BOSS CMASS','DESI ELG']
SURVEY=[(n,c,m) for n,c,m in zip(NAMES,[BLUE,RUST,TEAL],['o','s','^'])]
STYLES=[('Pooled adjustment',RUST,'s'),('Area adjustment',BLUE,'o')]


def interval(ax,y,r,c,m,scale=1000.,value='value',se='se'):
    dx=student.ppf(.975,r.groups-1)*r[se]*scale
    ax.errorbar(r[value]*scale,y,xerr=dx,c=c,fmt=m,ms=5,capsize=2.,
                lw=1.15,mec='white',mew=.55,zorder=4)


def fits():
    f,axes=plt.subplots(1,2,figsize=(10.6,4.78))
    f.subplots_adjust(left=.18,right=.98,top=.785,bottom=.148,wspace=.24)
    legend(f,STYLES)
    ys=[6.5,5.5,3.75,2.75,1.,0.]
    notes=[n+'   '+str(r)+'′' for n in NAMES for r in [1.5,2.1]]
    for j,tag in enumerate(TAGS):
        t=read('velocity_square_'+tag+'_fits')
        t=t[(t.width==6)&(t['case']=='main')&(t.field=='y4')]
        for a,key in zip(axes,['D','X']):
            for i,(name,c,m) in enumerate(STYLES):
                for h,r in enumerate([1.5,2.1]):
                    z=lookup(t,term=['joint_','area_'][i]+key,radius=r)
                    interval(a,ys[2*j+h]+.15-.30*i,z,c,m)
    for j,(a,title) in enumerate(zip(axes,['a   Repeated neighbor','b   Distinct neighbors'])):
        for y in [4.625,1.875]:
            a.axhline(y,lw=.7,color=GREY,alpha=.3)
        rows(a,ys,notes if j==0 else ['']*len(ys),r'$10^9\,\Delta y$ per unit '+['D','X'][j],title)
    save(f,'square_fits')


def gain():
    t=read('square_gain_regions')
    z=t[t.survey=='lrg'].copy()
    val=lookup(read('square_gain_paired'),survey='lrg',case='main',width=6,field='y4',radius=1.5)
    u=lookup(read('square_gain_support'),survey='lrg',case='main')
    f,(a,b)=plt.subplots(1,2,figsize=(10.4,4.14))
    f.subplots_adjust(left=.085,right=.982,top=.865,bottom=.17,wspace=.315)
    z['adjusted']=z.y4_15-z.slope*val.local
    size=16.*z.weight/z.weight.mean()
    for ax,field,col,name,ylabel in [
       (a,'rms',BLUE,'a   Normalization of the motion estimate','RMS before normalization'),
       (b,'adjusted',RUST,'b   Response in the 1.5′ aperture',r'Adjusted D slope  [$10^6\,\Delta y$]')]:
        ax.scatter(z.slope,z[field],s=size,alpha=.38,fc=col,ec='none')
        ax.axvline(u.weighted_mean,color=GREY,ls='--',lw=.9)
        ax.set_title(name,loc='left',pad=11)
        ax.set_xlabel('Within-area slope of X on D',labelpad=6)
        ax.set_ylabel(ylabel,labelpad=5)
        ax.grid(alpha=.13)
        for q in np.array_split(z.sort_values('slope').index.values,7):
            part=z.loc[q]
            x=np.average(part.slope,weights=part.weight)
            y=np.average(part[field],weights=part.weight)
            ax.scatter(x,y,c=INK,ec='white',s=43,lw=.65,zorder=4)
    b.axhline(0.,c=GREY,lw=.8)
    mu=np.average(z.adjusted,weights=z.weight)
    x=np.array([z.slope.min(),z.slope.max()])
    b.plot(x,mu+val.gain_per_sd*(x-u.weighted_mean)/u.sd,c=RUST,lw=1.5)
    np.testing.assert_allclose(z.leak@z.adjusted,val.delta,atol=1.e-10)
    save(f,'square_gain')


def centers():
    t=read('square_cluster_partition')
    t=t[(t.field=='y4')&(t.radius==1.5)&(t.term=='D')]
    w=read('square_offset_fits')
    w=w[(w.width==6)&(w.band=='near')&(w.field=='y4')&(w.radius==1.5)&(w.term=='D')]
    f,(a,b)=plt.subplots(1,2,figsize=(11.1,4.64))
    f.subplots_adjust(left=.13,right=.98,bottom=.155,top=.78,wspace=.58)
    legend(f,SURVEY)
    x=[4.35,3.,1.65,.30]
    y=[5.,3.8,1.45,.25]
    for i,(tag,(_,c,m)) in enumerate(zip(TAGS,SURVEY)):
        if tag!='elg':
            for j,label in enumerate(['inside5','annulus10','annulus20','outside20']):
                z=lookup(t,survey=tag,subset=label)
                if z.set95!='bounded':
                    raise ValueError('weak denominator')
                a.errorbar(100.*z.share,x[j]+.16-i*.32,xerr=100.*np.array([[z.share-z.low],[z.high-z.share]]),
                       fmt=m,color=c,ms=5,capsize=2.,lw=1.15)
        for j,(parent,role) in enumerate([('main','center'),('main','symmetric'),
                                          ('outside20','center'),('outside20','symmetric')]):
            z=lookup(w,survey=tag,parent=parent,role=role)
            interval(b,y[j]+.27-.27*i,z,c,m)
    rows(a,x,['≤ 5′','5–10′','10–20′','Beyond 20′'],'Share of original D slope  [%]',
         'a   Distance to an ACT cluster')
    rows(b,y,['Central','Displaced','Central','Displaced'],r'$10^9\,\Delta y$ per unit D',
         'b   Paired sky measurements')
    b.axhline(2.64,color=GREY,alpha=.38,lw=.65)
    b.text(.97,2.82,'No cluster cut',color=GREY,ha='right',va='bottom',
           transform=b.get_yaxis_transform(),fontsize=9)
    b.text(.97,2.46,'All positions clear to 20′',color=GREY,ha='right',va='top',
           transform=b.get_yaxis_transform(),fontsize=9)
    save(f,'square_centers')


def direct():
    z=read('square_local_fits')
    z=z[(z.width==6)&(z.field=='y4')&(z.radius==1.5)]
    f,axes=plt.subplots(1,2,figsize=(10.8,4.55))
    f.subplots_adjust(left=.19,right=.982,bottom=.15,top=.79,wspace=.27)
    legend(f,SURVEY)
    choices=[('main','proj'),('main','direct'),('main','smooth'),('outside20','smooth')]
    labels=['Projected','Direct','Direct + splines','Splines, clear to 20′']
    ticks=[4.8,3.35,1.9,0.]
    for ax,k,title in zip(axes,['D','X'],['a   Repeated neighbor','b   Distinct neighbors']):
        for j,(case,model) in enumerate(choices):
            for i,(tag,(_,c,m)) in enumerate(zip(TAGS,SURVEY)):
                r=lookup(z,survey=tag,case=case,model=model+'_'+k)
                interval(ax,ticks[j]+.29-.29*i,r,c,m,value='std',se='std_se')
        ax.axhline(.95,lw=.7,color=GREY,alpha=.36)
        rows(ax,ticks,labels if k=='D' else ['']*4,r'$10^9\,\Delta y$ per residual RMS',title)
    save(f,'square_direct')


if __name__=='__main__':
    fits()
    gain()
    centers()
    direct()
