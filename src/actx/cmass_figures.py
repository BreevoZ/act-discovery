"""Z8 and Z9. Separate the forecast, projection, and spectroscopic checks."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t as student
from .completeness_figures import read,lookup,legend,styling,save,BLUE,RUST,TEAL,GREY,INK
from .rank_figures import cross


def point(ax,y,row,style,scale=1.,vertical=False):
    _,color,marker=style
    df=row['df'] if 'df' in row.index else row.regions-1
    value=row.value*scale
    err=student.ppf(.975,df)*row.se*scale
    kw=dict(c=color,fmt=marker,ms=5,capsize=2,elinewidth=1.35,zorder=4)
    if vertical:
        ax.errorbar(y,value,yerr=err,**kw)
    else:
        ax.errorbar(value,y,xerr=err,**kw)


def calibrated():
    model=read('cmass_coefficients').query("variant=='main' and field=='mv_low'")
    pred=read('cmass_signals').query("width==6 and quantity=='exact_forecast' and case=='main'")
    proj=read('cmass_projection_values').query("width==6 and quantity=='parallel' and case=='main'")
    fig,(a,b)=plt.subplots(1,2,figsize=(10.2,4.8),gridspec_kw=dict(width_ratios=[1.,1.22]))
    fig.subplots_adjust(left=.081,right=.986,top=.88,bottom=.255,wspace=.59)
    cross(a,False)
    for foot,dx,c,marker,label in [('act',-.07,BLUE,'s','ACT'),('external',.07,RUST,'o','Planck')]:
        t=model[model.footprint==foot].sort_values('feature')
        a.errorbar(np.arange(4)+dx,t.beta*1000.,yerr=t.se*1000.*student.ppf(.975,t.regions-1),
                   color=c,marker=marker,lw=1.25,capsize=2,ms=5,label=label)
    a.set_xticks(np.arange(4),['0–5','5–10','10–15','15–24'])
    a.set_xlim(-.37,3.37)
    a.set_xlabel('CMASS annulus  [arcmin]',labelpad=7)
    a.set_ylabel(r'Grid coefficient  [$10^{-3}$ per count]')
    a.set_title('a   Calibration on the sky grid',loc='left',pad=10)
    a.legend(loc='upper right',frameon=False)
    styles=[('Forecast from other sky',TEAL,'D'),('Direct projection',BLUE,'o')]
    ticks=[6,5,4,2,1,0]
    labels=[]
    for y,foot,tag in zip(ticks,['act']*3+['external']*3,['elg_high','lrg_high','lrg_overlap']*2):
        exp='ACT' if foot=='act' else 'Planck'
        group={'elg_high':'ELG high','lrg_high':'LRG high','lrg_overlap':'LRG overlap'}[tag]
        labels.append(exp+'   '+group)
        for delta,data,style in zip([.17,-.17],[pred,proj],styles):
            v=lookup(data,footprint=foot,tag=tag)
            point(b,y+delta,v,style,1.e6)
    b.axhline(3,color=GREY,lw=.8,alpha=.35)
    styling(b,ticks,labels,r'Contribution to $10^6\,\Delta_C$','b   Lower-redshift template at DESI positions')
    b.set_xlim(-12,257)
    legend(fig,styles,top=.093)
    save(fig,'cmass_transfer')


def center():
    d=read('cmass_sky_positions').query("width==6 and optical=='center' and variant=='main' and tag!='lrg_overlap'")
    w=read('line_lensing').query("width==6 and variant=='main' and quantity=='parallel'")
    fig,(a,b)=plt.subplots(1,2,figsize=(10.,4.95))
    fig.subplots_adjust(left=.136,right=.987,bottom=.16,top=.81,wspace=.21)
    styles=[('ELG   1.20–1.60',RUST,'o'),('ELG   1.35–1.47',TEAL,'D'),('LRG   0.90–1.10',BLUE,'s')]
    ticks=[7.,5.7,4.4,2.6,1.3,0.]
    labels=['ACT   MV','ACT   pol.','Planck   MV','ACT   curl','ACT   150−90','Planck   MF']
    for y,foot,field in zip(ticks,['act','act','external']*2,
                            ['mv_low','pol_low','mv_low','curl_low','diff_low','mv_mf']):
        for name,ax in [('center',a),('control',b)]:
            for offset,tag,s in zip([.30,0.,-.30],['elg_high','gap','lrg_high'],styles):
                key=dict(footprint=foot,field=field)
                if tag=='gap':
                    v=lookup(w,mode=name,**key)
                else:
                    v=lookup(d,lensing=name,tag=tag,**key)
                point(ax,y+offset,v,s,1.e6)
    legend(fig,styles,top=.986)
    for x,lab,title in [(a,labels,'a   Convergence at the galaxy'),(b,['']*6,'b   Mean at displaced controls')]:
        styling(x,ticks,lab,r'Projected component  [$10^{-6}$] ',title)
        x.set_xlim(-52,144)
        x.axhline(3.5,color=GREY,lw=.8,alpha=.35)
    save(fig,'cmass_centers')


def wavelengths():
    table=read('line_bounds')
    v=read('line_aliases').query("width==6 and cap=='both' and window=='primary' and reference_weight=='catalog'")
    fig,(a,b)=plt.subplots(1,2,figsize=(10.3,4.65),gridspec_kw=dict(width_ratios=[1.17,1]))
    fig.subplots_adjust(left=.128,right=.987,top=.85,bottom=.25,wspace=.44)
    ticks=[3.6,2.4,1.2,0.]
    labels=['Hβ','[O III] 4960','[O III] 5008','Hα']
    a.axvspan(1.35,1.47,color=TEAL,alpha=.14)
    a.axvspan(1.31,1.33,color=RUST,alpha=.13)
    a.axvline(1.2,c=GREY,lw=.85,ls='--')
    a.text(1.41,1.8,'subset',rotation=90,va='center',ha='center',fontsize=10,c=TEAL)
    a.text(1.32,1.8,'sky line',rotation=90,va='center',ha='center',fontsize=9,c=RUST)
    pairs=[('DESI LRG',BLUE,'s'),('SDSS galaxies',TEAL,'D')]
    for y,line in zip(ticks,table.itertuples()):
        a.plot([line.lower,line.upper],[y,y],c=BLUE,alpha=.92,lw=6,solid_capstyle='butt')
        for dy,reference,style in zip([.16,-.16],['desi','sdss'],pairs):
            row=lookup(v,reference=reference,line=line.line,field='mark')
            point(b,y+dy,row,style,1.e4)
    for k in [a,b]:
        k.set_yticks(ticks,labels)
        k.set_ylim(-.58,4.2)
        k.tick_params(axis='y',length=0)
        k.spines['left'].set_visible(False)
    a.set_xlim(.83,1.605)
    a.set_xticks([.9,1.,1.1,1.2,1.3,1.4,1.5,1.6])
    a.set_xlabel(r'Redshift if fitted as [O II]',labelpad=7)
    a.set_title('a   Potential confusion for CMASS redshifts',loc='left',pad=10)
    a.grid(axis='x',alpha=.095)
    cross(b)
    b.set_xlim(-1.25,1.25)
    b.set_xlabel(r'Signed narrow excess  [$10^{-4}$]',labelpad=7)
    b.set_title('b   Marked pairs at 1–10 arcmin',loc='left',pad=10)
    legend(fig,pairs,top=.101)
    save(fig,'cmass_wavelengths')


def main():
    calibrated()
    center()
    wavelengths()


if __name__=='__main__':
    main()
