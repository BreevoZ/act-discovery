"""Z31. Pair-window response, survey subtraction, mask tests and spectral diagnostics."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY,lookup,legend
from .square_figures import interval
from .shell_figures import rows
from .random_radius_figures import KEYS,MAPS,LABELS
from . import pair_field_checks as checks


def results():
    t=read('pair_field_tests')
    return t[t.kernel.eq('quadratic')&t.width.eq(6)&t.test.eq('trace')]


def comparison():
    t=results()
    b=read('pair_field_components')
    c=read('pair_field_sensitivity')
    c=c[c.width.eq(6)]
    f,axes=plt.subplots(1,2,figsize=(11.55,6.25))
    f.subplots_adjust(left=.242,right=.98,top=.84,bottom=.11,wspace=.15)
    legend(f,MAPS)
    order=[('Near    galaxy centers',b,dict(term='data_anchor',window='near')),
           ('Near    random centers',b,dict(term='synthetic_anchor',window='near')),
           ('Near    difference',t,dict(window='near')),
           ('Far    difference',t,dict(window='far')),
           ('Near minus far',t,dict(window='near_minus_far'))]
    for label,case in [('95% usable','strict'),('Pre-mask subset','select5'),('Mask 5′ ACT disks','mask5'),
                        ('At least three tiles','deep')]:
        order.append((label,c,dict(case=case,window='near_minus_far')))
    ys=[9.,8.,7.,6.,4.5,3.,2.,1.,0.]
    for j,(ax,(key,title)) in enumerate(zip(axes,KEYS)):
        for y,(_,tab,where) in zip(ys,order):
            for h,(field,(_,color,m)) in enumerate(zip(LABELS,MAPS)):
                interval(ax,y+.155-.31*h,lookup(tab,filter=key,field=field,**where),color,m)
        for y in [5.25,3.75]:
            ax.axhline(y,lw=.8,c=GREY,alpha=.38)
        rows(ax,ys,[label if j==0 else '' for label,_,_ in order],
              r'Alignment   [$10^{-9}$ in y per expected center]',title)
    save(f,'pair_field')


def windows():
    t=results()
    f,axes=plt.subplots(1,2,figsize=(10.65,4.7))
    f.subplots_adjust(top=.79,left=.125,right=.977,bottom=.155,wspace=.29)
    legend(f,MAPS+[('Redshift-compatible ACT pairs',TEAL,'D')])
    labels=['0–12','12–24','24–48','48–72','84–108']
    ys=[4.,3.,2.,1.,0.]
    for i,key in enumerate(['r0_12','r12_24','r24_48','r48_72','far']):
        for j,(field,(_,col,shape)) in enumerate(zip(LABELS,MAPS)):
            v=lookup(t,window=key,filter='broad',field=field)
            interval(axes[0],ys[i]+.15-.30*j,v,col,shape,1000.*(2. if i<2 else 1.))
        v=lookup(t,window=key,filter='broad',field='matched')
        interval(axes[1],ys[i],v,TEAL,'D',1000.*(2. if i<2 else 1.))
    for ax,unit,title in zip(axes,[r'Broad y per 24 $h^{-1}$ Mpc   [$10^{-9}$]',r'Broad counts per 24 $h^{-1}$ Mpc   [$10^{-3}$]'],
                              ['a   Microwave maps','b   ACT detections']):
        rows(ax,ys,labels,unit,title)
    axes[0].set_ylabel(r'$|\Delta\chi|$   [$h^{-1}$ Mpc]',labelpad=6)
    save(f,'pair_field_radial')


def spectral():
    z=checks.p.collect(read_only=True)
    f,axes=plt.subplots(1,2,figsize=(10.8,4.46),sharex=True,sharey=True)
    f.subplots_adjust(left=.115,right=.976,top=.833,bottom=.17,wspace=.12)
    records=read('pair_field_spectral')
    for ax,key,label in zip(axes,['low','high'],['a   Redshift below .75','b   Redshift at least .75']):
        active=checks.s.keep(z,key)
        data=checks.s.get(z,key,active)
        fit=checks.s.mode(checks.m.fit(data),'near_minus_far')
        err=checks.trace(fit[1])[:,1,:]*1000.
        i,j,h=[checks.FIELDS.index(k) for k in ['T','triple','y4']]
        x=err[:,i]
        y=err[:,j]-err[:,h]
        corr=checks.correlation(x,y)
        rec=lookup(records,case=key,filter='broad',window='near_minus_far',width=6,
                   contrast='triple_minus_y4')
        np.testing.assert_allclose(rec.corr_T,corr,atol=1.e-10)
        ax.axhline(0.,lw=.7,c=GREY,alpha=.5)
        ax.axvline(0.,lw=.7,c=GREY,alpha=.5)
        ax.scatter(x,y,c=BLUE if key=='low' else RUST,alpha=.62,s=17,lw=0)
        xx=np.array([x.min(),x.max()])
        ax.plot(xx,xx*(x@y)/(x@x),c=INK,lw=1.2)
        ax.set_title(label,loc='left',pad=10)
        ax.text(.96,.91,'r = '+format(corr,'.3f').replace('-','−'),transform=ax.transAxes,ha='right')
        ax.set_xlabel('Temperature influence   [nK]',labelpad=6)
    axes[0].set_ylabel(r'Influence on y difference   [$10^{-9}$]',labelpad=5)
    save(f,'pair_field_spectral')


if __name__=='__main__':
    comparison()
    windows()
    spectral()
