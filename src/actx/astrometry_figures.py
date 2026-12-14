"""Z45. Position offsets, held-out registration scores and diagnostic failures."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from scipy.ndimage import gaussian_filter
from .completeness_figures import read,save,INK,GREY,TEAL,RUST,BLUE,lookup

CMAP=LinearSegmentedColormap.from_list('offset',[RUST,'#edb8a3','#fae7de','#fcfaf6','#aae0d6',TEAL,INK])


def density(a,key,title,fig):
    q=read('astrometry_density')
    d=q[q['sample']==key]
    z=d.pivot(index='north',columns='west',values='excess').to_numpy()
    sm=gaussian_filter(z*1000./d.fields.iloc[0],1.5,mode='constant')
    limit=np.max(sm)
    # A small, common fraction of the positive scale for negative noise.
    norm=TwoSlopeNorm(0.,-.24*limit,limit)
    im=a.imshow(sm,cmap=CMAP,norm=norm,origin='lower',extent=(-60.,60.,-60.,60.),
                interpolation='bilinear')
    a.plot([0.],[0.],'+',ms=11,mew=1.8,c=RUST)
    a.plot([15.],[15.],'o',ms=10,mfc='none',mec='white',mew=1.8)
    a.set(xticks=np.arange(-30,46,15),yticks=np.arange(-30,46,15),xlim=(-33,48),ylim=(-33,48))
    a.set_xlabel('West in RA coordinate   [arcsec]')
    a.set_ylabel('North   [arcsec]')
    cb=fig.colorbar(im,ax=a,pad=.045,shrink=.85,aspect=21)
    cb.set_label('Excess per thousand',fontsize=9.4)
    a.set_title(title,loc='left',pad=9)


def registration():
    fig=plt.figure(figsize=(10.7,7.5))
    grid=fig.add_gridspec(2,2,left=.12,right=.963,bottom=.09,top=.905,
                           height_ratios=(1.13,.8),hspace=.59,wspace=.44)
    a,b,c,d=[fig.add_subplot(u) for u in grid]
    density(a,'xray','a   eRASS1, western sky',fig)
    density(b,'lrg_east','b   DESI red galaxies, eastern sky',fig)
    q=read('astrometry_registration_test')
    z=read('astrometry_paired')
    c.axvline(0.,lw=1.,color=GREY)
    for k,ref in enumerate(['west','north','native']):
        row=lookup(q,against=ref)
        val=row.gain*1000.
        c.plot([row.lo95*1000.,row.hi95*1000.],[k+.09]*2,c=TEAL,lw=2.4)
        c.plot(val,k+.09,'o',c=TEAL,ms=6.)
        r=lookup(z,sample='lrg_east',reference=ref)
        c.errorbar(1000.*r.control_change,k-.12,xerr=1960.*r.control_se,fmt='s',c=RUST,capsize=2,ms=4.7)
    c.set(xlim=(-1.3,10.8),ylim=(-.6,2.55),yticks=[2,1,0],
          yticklabels=['Native','North only','West only'],xlabel='Gain per thousand')
    c.legend(handles=[Line2D([],[],c=col,marker=m,label=k) for k,m,col in
         [('LRG contrast','o',TEAL),('Local controls','s',RUST)]],
         loc='lower right',fontsize=8.7)
    c.set_title('c   Both shifts vs. alternatives, east',loc='left',pad=10)
    q=read('astrometry_mode')
    q=q[(q.sigma==14.)&(q.threshold==0.)&(q.group=='main')]
    d.axvline(15,lw=1.,ls=':',color=GREY,zorder=-3)
    d.axhline(15,lw=1.,ls=':',color=GREY,zorder=-3)
    for tag,area,label,col in [('xray_corrected','west','X-ray',TEAL),('lrg','east','Red, east',RUST),
                               ('lrg','west','Red, west',BLUE)]:
        u=lookup(q,tracer=tag,area=area)
        cov=np.array([[u.se_w**2,u.covariance],[u.covariance,u.se_n**2]])
        t=np.linspace(0,2.*np.pi,241)
        path=np.linalg.cholesky(cov)@np.stack([np.cos(t),np.sin(t)])*np.sqrt(-2.*np.log(.05))
        w=u.ra_west+path[0]
        n=u.dec_north+path[1]
        d.plot(w,n,c=col,lw=1.6,label=label)
        d.scatter(u.ra_west,u.dec_north,color=col,s=20)
    d.set_xlabel('West in RA coordinate   [arcsec]')
    d.set_ylabel('North   [arcsec]')
    d.set(xlim=(11.75,19.),ylim=(10.,17.9))
    d.legend(ncol=3,loc='upper center',fontsize=8.6,columnspacing=1.2)
    d.set_title('d   Fitted translations',loc='left',pad=10)
    save(fig,'astrometry_registration')


def diagnostics():
    fig,(a,b,c)=plt.subplots(1,3,figsize=(12.,4.5),gridspec_kw=dict(width_ratios=[1.,1.1,1.1]))
    fig.subplots_adjust(left=.07,right=.975,top=.845,bottom=.18,wspace=.38)
    x=read('astrometry_direction').query("statistic=='narrow'")
    y=read('astrometry_shift_direction')
    y=y[(y['mode']=='corrected')&(y.threshold==0.)&(y.statistic=='narrow')]
    a.axhline(0.,color=GREY,lw=.9)
    for i,(name,col,marker,lab) in enumerate([('native',RUST,'D','Native'),('both',TEAL,'o','Shifted')]):
        for radius in [20,30,40,50,60]:
            q=lookup(x,test=('main' if radius==40 else 'r'+str(radius))) if i==0 else lookup(y,radius=radius)
            a.errorbar(radius-1+2*i,q.value,yerr=q.se,color=col,fmt='none',capsize=2)
            a.plot(radius-1+2*i,q.value,marker,color=col,ms=5,label=lab if radius==20 else None)
    a.set(xlabel='Aperture   [arcsec]',ylabel='Narrowing   [arcsec²]',xticks=np.arange(20,61,10))
    a.legend(loc='lower right')
    a.set_title('a   Directional test',loc='left',pad=10)
    z=read('astrometry_synthetic')
    z=z[(z.radius==40.)&(z['shift']==0.)]
    b.axhline(0.,lw=.9,c=GREY)
    for name,col,style,label in [('floor',TEAL,'o','Truncate'),('round',RUST,'s','Round')]:
        q=z[z.method==name].sort_values('sigma')
        b.plot(q.sigma,q.mn,marker=style,color=col,ms=5,label=label)
    v=read('astrometry_residual')
    u=lookup(v,mode='corrected',group='main',model='native',radius=40.,threshold=0.)
    b.axhspan(u.n-u.n_se,u.n+u.n_se,fc=GREY,alpha=.38,label='Data')
    b.set(xlabel='Injected scatter   [arcsec]',ylabel='North offset   [arcsec]',
         ylim=(-1.9,17.),xticks=[3,6,10,14])
    b.legend(loc='center left')
    b.set_title('b   Simulated centering',loc='left',pad=10)
    z=read('astrometry_clusters').query("model=='native' and mask=='S'")
    c.axhline(0.,color=GREY,lw=.9)
    for j,(name,col,symbol,label) in enumerate([('clean',GREY,'o','Clean'),
         ('one',TEAL,'s','One flag'),('multiple',RUST,'D','More than one')]):
        q=z[z.group==name]
        c.errorbar(q.radius+(j-1)*.08,q.excess*100.,yerr=q.se*100.,fmt=symbol+'-',color=col,
                  label=label,ms=4.8,lw=1.4,capsize=2)
    c.set(xlabel='Search radius   [arcmin]',ylabel='Excess   [percentage points]',
          ylim=(-6.,105.),xlim=(.85,5.33),xticks=[1.2,3.,5.])
    c.legend(loc='center right',bbox_to_anchor=(1.,.21),fontsize=8.7)
    c.set_title('c   ACT finder flags',loc='left',pad=10)
    save(fig,'astrometry_diagnostics')


if __name__=='__main__':
    registration()
    diagnostics()
