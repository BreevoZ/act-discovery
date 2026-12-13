"""Diagnostic figures for Z1 and Z3b–Z5. Only previously tabulated estimands."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import t as student
from .figures import FIG,BLUE,RUST,INK,TEAL,GREY
from .rank_figures import read,cross
from .compact import staging

SYMBOLS=[('elg','DESI emission-line galaxies',RUST,'o'),('lrg','DESI luminous red galaxies',BLUE,'s')]


def save(fig,name):
    for fmt,kw in [('pdf',dict(metadata={'CreationDate':None,'ModDate':None})),('png',dict(dpi=180))]:
        dest=FIG/(name+'.'+fmt)
        with staging(dest) as f:
            fig.savefig(f,format=fmt,**kw)
    plt.close(fig)


def lookup(d,**where):
    sel=np.ones(len(d),bool)
    for name,value in where.items():
        sel&=(d[name].values==value)
    if np.count_nonzero(sel)!=1:
        raise ValueError(('nonunique estimate',where))
    return d[sel].iloc[0]


def legend(fig,styles,top=.99):
    keys=[Line2D([],[],color=c,ls='none',marker=m,ms=6,label=label) for label,c,m in styles]
    fig.legend(handles=keys,ncol=len(keys),loc='upper center',bbox_to_anchor=(.52,top),
               handletextpad=.3,columnspacing=2.)


def whisker(ax,y,row,c,marker,scale=1.):
    dx=student.ppf(.975,row.regions-1)*row.se*scale
    ax.errorbar(row.value*scale,y,xerr=dx,c=c,fmt=marker,capsize=2,ms=5,elinewidth=1.4,zorder=3)


def styling(ax,ticks,names,xlabel,title):
    cross(ax)
    ax.set_yticks(ticks,names)
    ax.tick_params(axis='y',length=0,pad=5)
    ax.spines['left'].set_visible(False)
    ax.set_xlabel(xlabel,labelpad=7)
    ax.set_title(title,loc='left',pad=10)
    ax.set_ylim(min(ticks)-.65,max(ticks)+.65)


def lensing():
    a=read('dipole_weights').query('footprint=="lens" and part=="all" and width==6')
    b=read('selection_planck').query('part=="all" and width==6')
    fig,(x,y)=plt.subplots(1,2,figsize=(10.3,4.7))
    fig.subplots_adjust(left=.135,right=.982,bottom=.15,top=.80,wspace=.59)
    legend(fig,[(u,c,m) for _,u,c,m in SYMBOLS])
    rows=[(a,'mv_low','original','ACT   uniform'),(a,'mv_low','catalog','ACT   catalog'),
          (b,'MV_low','unit','Planck   uniform'),(b,'MV_low','published','Planck   catalog')]
    ticks=[5.4,4.,1.8,.4]
    for yp,(tab,field,kind,label) in zip(ticks,rows):
        for shift,(tag,_,c,marker) in zip([.22,-.22],SYMBOLS):
            whisker(x,yp+shift,lookup(tab,survey=tag,contrast=kind,field=field),c,marker,1000.)
    x.axhline(2.9,color=GREY,alpha=.25,lw=.8)
    styling(x,ticks,[k[-1] for k in rows],r'Paired stack  $10^3\,\kappa$','a   Effect of catalog weights')
    x.set_xlim(-3.1,3.35)
    rows=[(a,'mv_low','ACT   baseline'),(a,'tt_low','temperature'),(a,'pol_low','polarization'),
          (a,'curl_low','curl'),(a,'diff_low','150−90 null'),(b,'MV_low','Planck   MV'),
          (b,'TT_low','temperature'),(b,'PP_low','polarization'),(b,'MV_mf','mean field')]
    ticks=[9,8,7,6,5,3,2,1,0]
    for yp,(tab,field,label) in zip(ticks,rows):
        for shift,(tag,_,c,marker) in zip([.18,-.18],SYMBOLS):
            whisker(y,yp+shift,lookup(tab,survey=tag,contrast='exact',field=field),c,marker,1000.)
    y.axhline(4,color=GREY,alpha=.25,lw=.8)
    styling(y,ticks,[k[-1] for k in rows],r'Within-group change  $10^3\,\Delta\kappa$',
            'b   Local completeness alone')
    y.set_xlim(-.55,2.13)
    save(fig,'completeness_lensing')


def dipole():
    d=read('dipole_diagnostics').query('width==6')
    a=read('dipole_weights').query('width==6 and footprint=="full" and part=="all"')
    fig,(x,y)=plt.subplots(1,2,figsize=(10.3,4.35))
    fig.subplots_adjust(left=.137,right=.974,bottom=.16,top=.8,wspace=.62)
    rows=[('cmass','all','CMASS'),('lrg','all','LRG'),('elg','all','ELG'),
          ('elg','ngc','ELG   north'),('elg','sgc','ELG   south'),('elg','shallow','ELG   1–2 tiles'),
          ('elg','deep','ELG   ≥3 tiles'),('elg','weight','ELG   catalog')]
    ticks=[8,7,6,4,3,2,1,0]
    for yp,(tag,v,label) in zip(ticks,rows):
        for k,shift,c,marker in [('B',.18,BLUE,'o'),('T',-.18,TEAL,'D')]:
            whisker(x,yp+shift,lookup(d,survey=tag,part=v,field=k),c,marker)
    x.axhline(5,color=GREY,alpha=.25,lw=.8)
    styling(x,ticks,[k[-1] for k in rows],r'$-G_T\cdot H_X$  [$\mu$K$^2$ arcmin$^{-2}$]',
            'a   Paired gradient product')
    x.set_xlim(-1.03,2.05)
    labels=[('change','Total change'),('add_C','Completeness'),('add_I','Imaging'),
            ('add_Z','Redshift success'),('add_R','Tile scaling'),('exact','Within group')]
    ticks=[7,5,4,3,2,0]
    for yp,(k,label) in zip(ticks,labels):
        for shift,(tag,_,c,marker) in zip([.18,-.18],SYMBOLS):
            whisker(y,yp+shift,lookup(a,survey=tag,field='B',contrast=k),c,marker)
    for sep in [1,6]:
        y.axhline(sep,color=GREY,alpha=.25,lw=.8)
    styling(y,ticks,[k[-1] for k in labels],r'Change for B  [$\mu$K$^2$ arcmin$^{-2}$]',
            'b   Contributions from weighting')
    y.set_xlim(-.1,.34)
    legend(fig,[('Ordinary B',BLUE,'o'),('Thermal-deprojected T',TEAL,'D'),('ELG',RUST,'o'),('LRG',BLUE,'s')])
    save(fig,'completeness_dipole')


def foreground():
    d=read('selection_optical').query('variant=="all" and window=="nominal" and width==6')
    f=read('foreground_depth_profiles').query('selection=="main" and cap=="both" and width==6 and depth=="one_minus_deep" and field=="difference"')
    fig,(x,y)=plt.subplots(1,2,figsize=(10.25,4.45))
    fig.subplots_adjust(left=.17,right=.978,bottom=.18,top=.85,wspace=.42)
    rows=[('elg_h','cmass','High ELG × CMASS'),('elg_h','eboss','High ELG × eBOSS'),
          ('lrg_h','cmass','High LRG × CMASS'),('lrg_l','eboss','Low LRG × eBOSS')]
    ticks=[3,2,1,0]
    for yp,(tag,ref,name) in zip(ticks,rows):
        for delta,key,c,m in [(.13,'unit',GREY,'o'),(-.13,'exact',BLUE,'s')]:
            whisker(x,yp+delta,lookup(d,center=tag,reference=ref,field=key),c,m,100.)
    styling(x,ticks,[k[-1] for k in rows],'Fractional excess  [%]','a   Separated redshifts, 3–10′')
    x.legend(handles=[Line2D([],[],ls='',marker=s,c=k,label=name,ms=5) for name,k,s in
             [('Unweighted',GREY,'o'),('Completeness shift',BLUE,'s')]],fontsize=8.5,
             loc='lower left',handletextpad=.35,borderaxespad=0.)
    x.set_xlim(-2.1,1.68)
    cross(y,False)
    for name,color,m,label in [('high',RUST,'o','ELG / random'),('raw',TEAL,'s','ELG / area'),
                                 ('random',GREY,'^','Random / area')]:
        sub=f[(f.channel==name)&(f.lo>=.2)&(f.hi<=5)&((f.hi-f.lo)<=1)].copy()
        sub=sub[(sub.lo!=.2)|(sub.hi!=1.)].sort_values('lo')
        center=(sub.lo+sub.hi)/2.
        err=student.ppf(.975,sub.regions-1)*sub.se*100.
        y.errorbar(center,100.*sub.value,yerr=err,c=color,fmt=m+'-',ms=4,lw=1.2,capsize=2,label=label)
    y.legend(loc='upper right',fontsize=8.5)
    y.set_title('b   Coverage sensitivity, high ELG',loc='left',pad=10)
    y.set_ylabel('Depth interaction  [percentage points]')
    y.set_xlabel('Angular separation  [arcmin]')
    y.set_xlim(.06,4.75)
    save(fig,'completeness_foreground')


def controls():
    d=read('shift_profiles')
    null=read('shift_max').iloc[0]
    f=read('selection_shift')
    fig,(x,y)=plt.subplots(1,2,figsize=(10.2,3.75))
    fig.subplots_adjust(left=.075,right=.98,top=.84,bottom=.20,wspace=.26)
    cross(x,False)
    cross(y,False)
    keys=d.loc[d.max_p.notna()].copy()
    keys['dx']=keys.offset.astype(float)
    x.axhspan(-null.q95,null.q95,color='#e8f2f6',alpha=.7)
    for tag,c in [('cmass',GREY),('lrg',BLUE),('elg',RUST)]:
        q=keys[keys.survey==tag]
        x.scatter(q.dx,q.offset_t,s=5,color=c,alpha=.55,label=tag.upper(),linewidth=0)
    x.set_xscale('symlog',linthresh=25.)
    x.set_xticks([-1800,-300,-60,0,60,300,1800],['−1800','−300','−60','0','60','300','1800'])
    x.set_xlabel('Right ascension shift  [arcmin]')
    x.set_ylabel('Displaced estimate / region SE')
    x.legend(loc='upper center',ncol=3,fontsize=8,handletextpad=.25,columnspacing=1.,markerscale=2)
    x.set_ylim(-4.4,4.9)
    x.set_title('a   Velocity scores • 1,536 offsets and cuts',loc='left',pad=9)
    y.axhspan(-f.q95.iloc[0],f.q95.iloc[0],color='#e8f2f6',alpha=.7)
    for tag,title,c,m in SYMBOLS:
        q=f[f.survey==tag]
        y.scatter(q['shift']+(.34 if tag=='lrg' else -.34),q.t,s=24,color=c,marker=m,label=tag.upper())
    y.set_ylim(-3.35,3.65)
    y.legend(loc='upper center',ncol=2)
    y.set_title('b   Planck completeness • 16 translated fields',loc='left',pad=9)
    y.set_xlabel('Right ascension shift  [degrees]')
    save(fig,'completeness_controls')


def main():
    lensing()
    dipole()
    foreground()
    controls()


if __name__=='__main__':
    main()
