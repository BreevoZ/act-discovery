"""Z33. Single-source profile prediction and stress tests."""
import numpy as np
import matplotlib.pyplot as plt
from .completeness_figures import read,save,BLUE,TEAL,RUST,INK,GREY,lookup,legend
from .shell_figures import rows
from .square_figures import interval

STYLES=[('Observed',INK,'o'),('Predicted',BLUE,'s'),('Difference',RUST,'D')]
COMPARE=[('main','All anchors'),('low','Redshift below .75'),('high','Redshift at least .75'),
         ('strict','95% usable'),('select5','Before masking'),('mask5','After masking')]
FIELDS=[('y4','a   Ordinary y'),('cib4','b   One CIB constraint')]


def main():
    t=read('member_tests')
    fig,axes=plt.subplots(1,2,figsize=(11.4,5.54),sharex=True)
    fig.subplots_adjust(left=.2,right=.98,top=.81,bottom=.12,wspace=.12)
    legend(fig,STYLES)
    ticks=[7.,5.6,4.6,3.2,1.8,.8]
    names=[v for k,v in COMPARE]
    for j,(ax,(f,label)) in enumerate(zip(axes,FIELDS)):
        for y,(case,_) in zip(ticks,COMPARE):
            v=lookup(t,model='base',case=case,field=f,width=6)
            for k,(name,err) in enumerate([('observed','observed_se'),('pred','pred_se'),('value','se')]):
                _,c,m=STYLES[k]
                interval(ax,y+.246*(1-k),v,c,m,value=name,se=err)
        for b in [6.3,3.9,2.5]:
            ax.axhline(b,c=GREY,lw=.7,alpha=.35)
        rows(ax,ticks,names if not j else ['']*len(ticks),
             r'Response   [$10^{-9}$ in y per expected center]',label)
    save(fig,'member_transfer')


def stability():
    d=read('member_tests')
    p=read('member_pixel')
    entries=[('base','Unit counts, 24°'),('remote','Unit counts, 60°'),('all','In-sample fit'),
            ('short','Through 3.7′'),('medium','Through 12′'),('large','Through 26′'),
            ('coarse','Five rings'),('one_z','Single redshift bin'),('weight','Survey weights'),
            ('joint','Unit and weight')]
    ticks=[10,9,8,6.5,5.5,4.5,3,2,.5,-.5]
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11.2,5.78))
    fig.subplots_adjust(left=.197,right=.975,top=.858,bottom=.13,wspace=.14)
    style=[('Ordinary y',BLUE,'o'),('One CIB constraint',TEAL,'s')]
    legend(fig,style)
    for y,(key,_) in zip(ticks,entries):
        for k,(field,_) in enumerate(FIELDS):
            _,c,mark=style[k]
            yy=y+.15-.3*k
            v=lookup(d,case='main',model=key,width=6,field=field)
            interval(ax,yy,v,c,mark,value='pred',se='pred_se')
            r=lookup(p,model=key,width=6,field=field)
            interval(bx,yy,r,c,mark,scale=1.e4)
    for a0 in (ax,bx):
        for y in [7.25,3.75,1.25]:
            a0.axhline(y,c=GREY,lw=.65,alpha=.42)
    rows(ax,ticks,[e[1] for e in entries],r'Predicted pair integral   [$10^{-9}$ in y]',
         'a   Prediction for the primary sample')
    rows(bx,ticks,['']*len(ticks),r'Fraction of map power saved   [$10^{-4}$]',
         'b   Pixel prediction')
    save(fig,'member_restrictions')

def cancellation():
    v=read('member_central')
    t=read('member_partition')
    fig,(a,b)=plt.subplots(1,2,figsize=(11.25,5.1))
    fig.subplots_adjust(left=.135,right=.982,top=.79,bottom=.134,wspace=.39)
    styles=[('Ordinary y',BLUE,'o'),('One CIB constraint',TEAL,'s'),
            ('Change with constraint',RUST,'D')]
    legend(fig,styles)
    y=[6.2,4.9,3.6,2.3,.58]
    for u,z in zip(y,[.4,.575,.75,.925,-1.]):
        for i,field in enumerate(['y4','cib4','cib_change']):
            _,color,mark=styles[i]
            r=lookup(v,model='unit',field=field,z0=z)
            interval(a,u+.27-.27*i,r,color,mark)
    a.axhline(1.44,color=GREY,lw=.7,alpha=.38)
    rows(a,y,['.400–.575','.575–.750','.750–.925','.925–1.10','Mean'],
         r'Disk minus next annulus   [$10^{-9}$ in y]','a   Central profile by redshift')
    y=[7,6,5,4,3,1.5,.5]
    for k,u in zip(['r0','r1','r2','r3','r4','outer','prediction'],y):
        r=lookup(t,case='main',field='cib_change',term=k)
        interval(b,u,r,RUST,'D')
    b.axhline(2.25,color=GREY,lw=.7,alpha=.38)
    b.axhspan(.08,.92,color=RUST,alpha=.065,lw=0)
    rows(b,y,['0–0.8′','0.8–1.6′','1.6–3.7′','3.7–12′','12–60′','0.8–60′','Total'],
         r'Change in prediction   [$10^{-9}$ in y]','b   Contributions to the pair integral')
    save(fig,'member_cancellation')


if __name__=='__main__':
    main()
    stability()
    cancellation()
