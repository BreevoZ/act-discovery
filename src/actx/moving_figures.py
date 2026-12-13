"""Z28. Optical and sky cross-radius responses, masks and error diagnostics."""
import numpy as np
import pandas as pd
from .figures import RESULTS
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from .completeness_figures import read,save,BLUE,RUST,TEAL,INK,GREY,lookup,legend
from .rank_figures import cross
from .shell_figures import rows
from .square_figures import interval,SURVEY,TAGS

TAGS=TAGS[:2]
SURVEY=SURVEY[:2]
MAPS=[('Ordinary y',BLUE,'o'),('CIB deprojected y',RUST,'s')]


def matrices():
    t=read('moving_matrix')
    t=t[(t.model=='joint')&(t['filter']=='edge')]
    f,axes=plt.subplots(2,3,figsize=(10.6,6.4))
    f.subplots_adjust(left=.115,right=.985,bottom=.12,top=.90,hspace=.30,wspace=.21)
    cmap=LinearSegmentedColormap.from_list('response',[RUST,'#fbfaf7',BLUE])
    radii=[8,12,16]
    for h,(field,title,k,lim,prec) in enumerate([
           ('spectra','Neighbors',1.,1.1,3),('matched','ACT pairs   × 1,000',1.e3,5.,2),
           ('y4',r'Compton $y$   × $10^9$',1.e3,2.,2)]):
        for j,tag in enumerate(TAGS):
            ax=axes[j,h]
            z=t[t.field.eq(field)&t.survey.eq(tag)].sort_values(['optical','measured'])
            x=k*z.value.to_numpy().reshape(3,3)
            y=k*z.se.to_numpy().reshape(3,3)
            ax.imshow(x,vmin=-lim,vmax=lim,cmap=cmap,aspect='auto')
            for i,m in np.ndindex((3,3)):
                color='white' if abs(x[i,m])>.65*lim else INK
                label=f'{x[i,m]:.{prec}f}'.replace('-','−')
                label=label.replace('−0.000','0.000') if prec==3 else label.replace('−0.00','0.00')
                ax.text(m,i-.10,label,ha='center',va='center',color=color,fontweight='bold')
                ax.text(m,i+.17,f'±{y[i,m]:.{prec}f}',ha='center',va='center',color=color,fontsize=8.2)
                if i==m:
                    ax.add_patch(Rectangle((m-.49,i-.49),.98,.98,lw=1.35,ec=INK,fc='none'))
            if j==0:
                ax.set_title(title,loc='left',pad=13)
            ax.set_xticks(range(3),radii)
            ax.set_yticks(range(3),radii)
            ax.tick_params(length=0,pad=6)
            if h==0:
                ax.set_ylabel(SURVEY[j][0]+'\nOptical radius',labelpad=8)
            if j==1:
                ax.set_xlabel('Measurement radius',labelpad=7)
    save(f,'moving_matrix')


def robustness():
    t=read('moving_mask_fits')
    t=t[(t.width==6)&(t.scale=='raw')&(t.comparison=='none')&(t.test=='trace')]
    f,axes=plt.subplots(2,2,figsize=(11.35,8.55))
    f.subplots_adjust(left=.176,right=.985,bottom=.082,top=.884,hspace=.425,wspace=.15)
    legend(f,MAPS)
    cases=['native','sub_new','main','shared','strict','select5','mask5','select10','mask10','clear']
    lab=['Joint','Finer pixels','Main','All radii controlled','95% coverage','5′ sample','5′ sample, masked',
         '10′ sample','10′ sample, masked','No nearby detection']
    ys=[10.,9.,8.,7.,6.,4.5,3.5,2.,1.,0.]
    for i,tag in enumerate(TAGS):
        for j,(name,title) in enumerate([('edge','Local edge'),('broad','Broad contrast')]):
            ax=axes[i,j]
            v=t[t.survey.eq(tag)&t['filter'].eq(name)]
            for k,sel in enumerate(cases):
                for m,(_,col,mark) in enumerate(MAPS):
                    point=lookup(v,selection=sel,field=['y4','cib4'][m])
                    interval(ax,ys[k]+.16-.32*m,point,col,mark)
            for y in [5.25,2.75]:
                ax.axhline(y,lw=.75,c=GREY,alpha=.35)
            rows(ax,ys,lab if j==0 else ['']*len(lab),r'Same-radius excess   [$10^{-9}$]',
                 SURVEY[i][0]+'    '+title)
    save(f,'moving_robustness')


def directions():
    t=read('moving_circle')
    z=read('moving_sign')
    t=t[t['filter']=='edge']
    z=z[(z.width==6)&z.test.eq('all')&(z['filter']=='edge')]
    f,axes=plt.subplots(2,2,figsize=(10.5,6.6),sharex=True,sharey='row')
    f.subplots_adjust(top=.85,bottom=.115,left=.11,right=.98,hspace=.20,wspace=.12)
    legend(f,MAPS)
    for j,tag in enumerate(TAGS):
        a,b=axes[:,j]
        cross(a,False)
        a.set_title(SURVEY[j][0],loc='left',pad=8)
        for name,(_,c,m) in zip(['y4','cib4'],MAPS):
            w=t[t.survey.eq(tag)&t.field.eq(name)]
            x=w.angle.values
            value=1.e3*w.value.values
            half=1.e3*w.se.values
            a.plot(x,value,c=c,marker=m,markevery=20,ms=4.,lw=1.5)
            a.fill_between(x,value-half,value+half,alpha=.13,color=c)
            b.semilogy(x,w.p,c=c,lw=1.4,alpha=.88)
            result=lookup(z,survey=tag,field=name)
            b.scatter(result.angle,result.p,c=c,marker=m,s=46,ec='white',lw=.8,zorder=5)
        b.axhline(.05,c=GREY,lw=.8,ls='--')
        b.set_xticks(np.arange(0,181,30))
        b.set_xlim(-2.,182.)
        b.set_xlabel('Contrast direction   [degrees]',labelpad=6)
        b.grid(axis='y',alpha=.12)
    axes[0,0].set_ylabel(r'Edge response   [$10^{-9}$]',labelpad=6)
    axes[1,0].set_ylabel('One-sided sign probability',labelpad=6)
    save(f,'moving_direction')


def calibration():
    # The literal model name 'null' must survive CSV loading.
    t=pd.read_csv(RESULTS/'moving_sign_sim.csv',keep_default_na=False)
    if len(t)!=180 or t.duplicated(['model','test','survey','width']).any():
        raise ValueError('incomplete simulation table')
    models=['null','single','paired','skew','two','mixed']
    labs=['Zero mean','Single shape','Paired noise','Skewed noise','Two components','Local mixture']
    f,axes=plt.subplots(2,3,figsize=(11.,6.5),sharex=True)
    f.subplots_adjust(top=.81,left=.085,right=.98,bottom=.115,hspace=.49,wspace=.34)
    styles=[('Sign, DESI LRG',BLUE,'o'),('Sign, CMASS',RUST,'s'),
            ('t, DESI LRG',TEAL,'^'),('t, CMASS',GREY,'D')]
    legend(f,styles,.984)
    for j,(ax,key) in enumerate(zip(axes.flat,models)):
        for h,(_,color,mark) in enumerate(styles):
            z=t[t.model.eq(key)&t.test.eq('all' if h<2 else 'all_t')&t.survey.eq(TAGS[h%2])]
            z=z.sort_values('width')
            ax.errorbar(np.arange(3)+.065*(h-1.5),100.*z.rate,yerr=100.*z.mc,
                        fmt=mark+'-',ms=4.,capsize=2,lw=1.1,color=color)
        ax.set_title(labs[j],loc='left',pad=9)
        ax.set_xticks(range(3),['6°','18°','36°'])
        ax.set_xlim(-.28,2.28)
        if j<4:
            ax.axhline(5.,ls='--',color=GREY,lw=.9)
        ax.set_ylim(-.6,[8.,8.,14.,76.,102.,102.][j])
        ax.grid(axis='y',alpha=.13)
        if j%3==0:
            ax.set_ylabel('Rejections   [%]',labelpad=5)
        if j>=3:
            ax.set_xlabel('Group width',labelpad=6)
    save(f,'moving_calibration')


if __name__=='__main__':
    for fig in (matrices,robustness,directions,calibration):
        fig()
