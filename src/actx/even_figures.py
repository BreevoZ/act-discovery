"""Z24. Effects of even balance, finite-region calibration and mask selection."""
import numpy as np
from scipy.stats import t as student
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY,lookup,legend
from .shell_figures import point,rows

COLORS=[(BLUE,'o'),(RUST,'s')]
STYLES=[('Z23 sign fit',BLUE,'o'),('Z24 smooth balance',RUST,'s')]


def heading(ax,title,x,y):
    ax.set_title(title,loc='left',pad=11)
    ax.set_xlabel(x,labelpad=6)
    ax.set_ylabel(y,labelpad=5)
    ax.grid(alpha=.15)


def balance():
    t=read('even_bound_design')
    w=read('even_bound_estimates')
    w=w[(w.width==6)&(w['case']=='primary')&(w.kind=='value')]
    f,(a,b)=plt.subplots(1,2,figsize=(10.9,4.49))
    f.subplots_adjust(left=.082,right=.978,bottom=.17,top=.786,wspace=.55)
    x=t.retained*100.
    y=t.bound*100.
    a.axvspan(35,60,facecolor=GREY,alpha=.13)
    a.axvline(60,color=GREY,lw=.9,ls='--')
    a.text(47.5,13.,'Below 60%\nretention',ha='center',fontsize=9,color=GREY)
    a.plot(x,y,c=INK,alpha=.62,lw=1.4,zorder=1)
    for j,(xi,yi) in enumerate(zip(x,y)):
        color,m={0:COLORS[0],3:COLORS[1]}.get(j,(INK,'D'))
        a.scatter(xi,yi,marker=m,color=color,edgecolor='white',lw=.6,s=47,zorder=4)
        dx,dy=[(-31,0),(-28,3),(-35,3),(5,-11),(0,9)][j]
        a.annotate('λ = 0' if j==0 else str(t.penalty.iloc[j]),(xi,yi),
                   xytext=(dx,dy),textcoords='offset points',c=color,fontsize=9)
    a.set(xlim=(35,104),ylim=(.24,26.5),yscale='log')
    a.set_yticks([.3,1.,3.,10.,20.],['0.3','1','3','10','20'])
    heading(a,'a   Worst bias at L = 100 nK','Equal-noise information retained  [%]',
            'Maximum even bias  [nK]')
    select=[('B',1.5),('B',2.1),('T',1.5),('T',2.1),('B_minus_T',1.5),('B_minus_T',2.1)]
    v=[5.8,4.8,3.4,2.4,1.,0.]
    for j,(c,m) in enumerate(COLORS):
        for (field,r),y0 in zip(select,v):
            z=lookup(w,field=field,radius=r,penalty=[0,256][j])
            point(b,y0+.16-.32*j,z,c,m,1000.)
    for h in [4.1,1.7]:
        b.axhline(h,c=GREY,lw=.7,alpha=.4)
    rows(b,v,[field.replace('_minus_',' − ')+f'    {r}′' for field,r in select],
         'Signed slope  [nK per proxy unit]','b   Pointwise 95% intervals')
    legend(f,STYLES)
    save(f,'even_balance')


def trends():
    t=read('even_curve_terms')
    t=t[(t.width==6)&(t.kind=='level')&(t.radius==1.5)]
    f,(a,b)=plt.subplots(1,2,figsize=(10.77,4.36))
    f.subplots_adjust(left=.09,right=.98,bottom=.16,top=.855,wspace=.27)
    for ax,vec,colors,title,yname in [
            (a,[('B','Blackbody'),('T','Thermal SZ deprojected')],COLORS,
             'a   Temperature at 1.5′','Relative temperature  [nK]'),
            (b,[('y4','Standard'),('cib4','CIB deprojected'),('triple','Three constraints')],
             COLORS+[(TEAL,'D')],'b   Compton maps at 1.5′',r'Relative Compton $y$  [$10^{-9}$]')]:
        ax.axhline(0.,ls='--',lw=.8,c=GREY)
        for j,((field,name),(c,m)) in enumerate(zip(vec,colors)):
            h=t[t.field==field].sort_values('hi')
            x=h.hi.values
            dx=(j-.5*(len(vec)-1))*.071
            mu=h.value.values*1000.
            ax.plot(np.r_[0.,x+dx],np.r_[0.,mu],color=c,lw=1.1,alpha=.65)
            ax.errorbar(x+dx,mu,yerr=h.se*1000.*student.ppf(.975,h.regions-1),
                        c=c,fmt=m,capsize=2.,ms=4.5,lw=1.21,label=name)
        ax.set_xlim(-.15,4.25)
        ax.set_xticks([0,.5,1,1.5,2,2.5,3,4])
        ax.legend(loc='lower left' if ax==a else 'upper left',fontsize=8.8)
        heading(ax,title,'Proxy magnitude  |q|',yname)
    save(f,'even_curves')

def calibration():
    table=read('even_sign_simulation')
    floor=read('even_gaussian_floor')
    f,(a,b)=plt.subplots(1,2,figsize=(10.54,4.3))
    f.subplots_adjust(left=.082,right=.98,bottom=.17,top=.85,wspace=.25)
    barlabels=['Fixed error','Refit error','Raw score','Bonferroni t']
    for j,(name,c) in enumerate(zip(['fixed','refit','raw','bonferroni'],[RUST,TEAL,BLUE,GREY])):
        z=table[table.method==name].sort_values('width')
        a.bar(np.arange(3)+(j-1.5)*.19,z.rate*100.,.178,color=c,alpha=.91,label=barlabels[j])
    a.set_xticks([0,1,2],['6°  /  216','18°  /  43','36°  /  16'])
    a.set_ylim(0,105)
    a.legend(loc='upper left',handlelength=1.25)
    a.axhline(5,c=INK,ls='--',lw=.9)
    heading(a,'a   Conditional ACT sign experiments','Region width  /  group count',
            'Families rejected at 5%  [%]')
    for tests,c,m in [(16,TEAL,'s'),(160,BLUE,'o'),(1536,RUST,'D')]:
        z=floor[(floor.tests==tests)&(floor.groups<=32)]
        b.plot(z.groups,z.floor*100.,lw=1.6,c=c,label=f'{tests:,} tests',marker=m,ms=3.8,markevery=2)
    b.legend(loc='upper right',handlelength=1.8)
    b.set(xlim=(7.6,32.5),ylim=(-2,105))
    b.set_xticks(np.arange(8,33,4))
    b.axhline(5,c=INK,lw=.9,ls='--')
    heading(b,'b   Analytic floor with independent normals',
            'Equal-weight groups','Minimum rejection  [%]')
    save(f,'even_calibration')


def severity():
    a0=read('even_sign_direct')
    a0=a0.set_index('family').loc[['Z1','Z5','Z18','Z19','Z24']].reset_index()
    z=read('even_sign_bias')
    z=z[(z.family=='Z24')&(z.width==6)&(z.sky=='grid')&(z.field=='B')&
        (z.radius==1.5)&(z.gamma<=1.2)]
    f,(a,b)=plt.subplots(1,2,figsize=(10.7,4.57))
    f.subplots_adjust(left=.085,right=.983,bottom=.17,top=.83,wspace=.36)
    y=np.arange(len(a0))[::-1]
    a.axvspan(0,1,facecolor=GREY,alpha=.10)
    a.axvline(1,c=INK,lw=.95,ls='--',label='Fixed-error ceiling')
    a.hlines(y,a0.minimum/a0.ceiling,a0.maximum/a0.ceiling,color=TEAL,lw=1.6)
    for name,text,c,m in [('minimum','Minimum',TEAL,'|'),('median','Median',TEAL,'o'),
                         ('observed','Observed',RUST,'D')]:
        a.scatter(a0[name]/a0.ceiling,y,color=c,s=70 if m=='|' else 35,marker=m,label=text,zorder=4)
    a.legend(loc='lower right',fontsize=8.7,ncol=2,handlelength=1.25,columnspacing=1.1)
    a.set_yticks(y,a0.family)
    a.set(xlim=(0,(a0.maximum/a0.ceiling).max()*1.04),ylim=(-1.48,4.55))
    heading(a,'a   Full 36° sign orbits','Maximum |t|  /  fixed-error ceiling','Control family')
    b.axhline(.05,c=INK,lw=1.,ls='--')
    for u,k,c,m in [(0.,0.,TEAL,'o'),(.1,0.,BLUE,'s'),(0.,.0005,RUST,'D'),(.1,.0005,GREY,'^')]:
        t=z[(z.L==u)&(z.K==k)].sort_values('gamma')
        b.plot(t.gamma,t.adj_high,color=c,marker=m,ms=4.55,
               label=f'L = {1000*u:g},  K = {1000*k:g}')
    b.set(yscale='log',xlim=(.99,1.21),ylim=(.016,.65))
    ticks=[.02,.05,.1,.2,.5]
    b.set_yticks(ticks,[f'{t:g}' for t in ticks])
    b.set_yticks([],minor=True)
    b.legend(fontsize=8.45,loc='upper left',handlelength=1.6)
    heading(b,'b   Central B, 1.5′ under sign imbalance',
            r'Maximum positive sign odds  $\Gamma$','Holm p upper bound')
    save(f,'even_sensitivity')

def selection():
    m=read('even_mask_angles')
    a=m[(m.field=='B')&(m.radius==1.5)&(m['mask']=='change')].sort_values('angle')
    trial=read('even_mask_trials')
    sample=trial[(trial.field=='B')&(trial.radius==1.5)]
    t=read('even_mask_contrasts')
    t=t[(t.field=='B')&(t.width==6)&(t.radius==1.5)]
    theta=np.linspace(0.,180.,301)
    phi=np.deg2rad(2*theta)
    v=lookup(t,kind='mean').value+lookup(t,kind='cos2').value*np.cos(phi)+lookup(t,kind='sin2').value*np.sin(phi)
    f,(x,y)=plt.subplots(1,2,figsize=(10.9,4.42))
    f.subplots_adjust(left=.084,right=.98,bottom=.155,top=.835,wspace=.29)
    x.axhline(0.,c=INK,lw=.88,ls='--')
    x.errorbar(a.angle,a.value*1000.,yerr=a.se*1000.,color=BLUE,fmt='o',lw=.88,ms=4.8,
               capsize=1.72,label='Change ± 1 SE')
    x.plot(theta,v*1000.,c=TEAL,lw=1.4,label='Mean + second harmonic')
    initial=a.value.iloc[0]*1000.
    x.scatter([0.],[initial],s=45,color=RUST,marker='D',zorder=5)
    x.set_xticks(np.arange(0,181,30))
    x.set_xlim(-5,182)
    x.margins(y=.22)
    x.legend(loc='upper right',fontsize=8.7,ncol=2,handlelength=1.3,columnspacing=.9)
    heading(x,'a   Same sky, rotated eligibility','Rotation about the galaxy  [degrees]',
            'Strict − ordinary B at 1.5′  [nK per unit]')
    y.hist(sample.change*1000.,bins=15,color=BLUE,alpha=.77,edgecolor='white',linewidth=.7)
    y.axvline(initial,color=RUST,ls='-',lw=1.9,label='Actual 0° mask')
    y.axvline(sample.change.mean()*1000.,color=INK,lw=1.15,ls='--',label='Mean under thinning')
    y.margins(y=.23)
    y.legend(loc='upper right',fontsize=8.7,ncol=2,handlelength=1.3,columnspacing=.9,
             frameon=True,framealpha=1.,edgecolor='none',borderpad=.24)
    heading(y,'b   Random losses with matched counts',
            'Change in central B at 1.5′  [nK per unit]','Number of trials')
    save(f,'even_mask')


if __name__=='__main__':
    balance()
    trends()
    calibration()
    severity()
    selection()
