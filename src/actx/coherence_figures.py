"""Z11 figures. Unadjusted t intervals for each slope, with shared sky noted in text."""
import matplotlib.pyplot as plt
from .completeness_figures import read,lookup,styling,legend,whisker,save,BLUE,RUST,GREY,TEAL

KEY=[('CMASS',BLUE,'o'),('DESI   0.40–0.70',RUST,'s'),('DESI   0.75–1.10',TEAL,'D')]


def samples():
    t=read('coherence_values').query('quantity=="slope" and width==6')
    d=read('companion_values').query('quantity=="slope" and width==6 and sky=="far"')
    return [t]+[d.loc[d['sample']==k] for k in ['low','high']]


def slope(d,field='y4_10',mask='gas',layer='full',score='near',cut='all'):
    return lookup(d,footprint=mask,level=layer,field=field,cut=cut,score=score)


def first():
    data=samples()
    fig,(a,b)=plt.subplots(1,2,figsize=(11.2,4.9))
    fig.subplots_adjust(left=.16,right=.984,top=.81,bottom=.15,wspace=.65)
    legend(fig,KEY,top=1.)
    ticks=[6.,4.5,3.,1.5,0.]
    for tab,(_,color,sym),dy in zip(data,KEY,[.34,0.,-.34]):
        for y,opts in zip(ticks,[dict(layer='count'),dict(layer='rings'),dict(layer='angle'),
                                 {},dict(mask='clear')]):
            whisker(a,y+dy,slope(tab,**opts),color,sym,1000.)
        for y,score in zip(ticks,['near','short','shoulder','far','remote']):
            whisker(b,y+dy,slope(tab,score=score),color,sym,1000.)
    xlabel=r'Compton $y$ per companion  [$10^{-9}$]'
    styling(a,ticks,['Exact count','+ Radial counts','+ Pair angles','+ Redshifts','Full, clear to 15′'],
            xlabel,'a   Cumulative adjustments')
    a.axhline(.75,color=GREY,lw=.8,alpha=.35)
    a.set_xlim(-16,51)
    styling(b,ticks,['0–1,500','0–750','1,500–3,000','6,000–7,500','12,000–13,500'],
            xlabel,'b   Redshift separation in km/s')
    b.set_xlim(-54,60)
    for ax,y in [(a,1.5),(b,6.)]:
        ax.axhspan(y-.56,y+.56,zorder=-10,color=BLUE,alpha=.055,lw=0)
    save(fig,'coherence_pressure')


def second():
    t=samples()[0]
    fig,(a,b)=plt.subplots(1,2,figsize=(11.1,4.9))
    fig.subplots_adjust(left=.17,right=.986,top=.84,bottom=.24,wspace=.6)
    ticks=[6.,4.8,3.6,2.4,1.2,0.]
    keys=[('act','mv_low'),('act','tt_low'),('act','pol_low'),('act','curl_low'),
          ('act','diff_low'),('external','mv_low')]
    for y,(p,name) in zip(ticks,keys):
        for dy,tail,color,sym in [(.17,'',BLUE,'o'),(-.17,'_ctrl',GREY,'D')]:
            whisker(a,y+dy,slope(t,field=name+tail,mask=p),color,sym,1000.)
    styling(a,ticks,['ACT   MV','Temperature','Polarization','Curl','Frequency null','Planck   MV'],
            r'$\kappa$ per companion  [$10^{-3}$]','a   Lensing and controls')
    a.axhline(.6,color=GREY,lw=.8,alpha=.3)
    a.set_xlim(-2.5,4.)
    ticks=[5.5,4.3,3.1,1.2,0.]
    for y,name in zip(ticks,['y4_3','y4_6','y4_10','cib4_10','triple_10']):
        for dy,mask,color,sym in [(.17,'gas',RUST,'o'),(-.17,'clear',TEAL,'s')]:
            whisker(b,y+dy,slope(t,field=name,mask=mask),color,sym,1000.)
    styling(b,ticks,['3′   baseline','6′   baseline','10′   baseline','10′   CIB','10′   triple'],
            r'Compton $y$ per companion  [$10^{-9}$]','b   Aperture and spectral tests')
    b.axhline(2.15,color=GREY,lw=.8,alpha=.3)
    b.set_xlim(-36,74)
    legend(fig,[('Center',BLUE,'o'),('Displaced mean',GREY,'D'),
                ('3.7′ clearance',RUST,'o'),('15′ clearance',TEAL,'s')],top=.086)
    save(fig,'coherence_controls')


if __name__=='__main__':
    first()
    second()
