"""Z60–61. Conditional stacks at galaxies and survey randoms."""
import numpy as np
from .completeness_figures import read,save,GREY,TEAL,RUST,BLUE,INK,lookup
from .microwave_center_figures import canvas
from .registration_diagnostics import forest

PROFILES=['all','D','A','joint']
TICKS=['None','Disk','Ring','Both']
STYLE=[('galaxy','Galaxy',BLUE,'o',-.16),('random','Random',RUST,'s',0.),
       ('residual','Difference',TEAL,'D',.16)]


def trace(ax,t,x,offset,col,marker,label,scale=1000.,field='value',se='se',connect=False):
    v,e=np.array([(q[field],q[se]) for q in t]).T
    ax.errorbar(np.array(x)+offset,scale*v,yerr=1.96*scale*e,ms=5.,c=col,
                marker=marker,ls='-' if connect else 'none',lw=1.25,label=label,capsize=2)


def galaxies():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.123,wspace=.49,hspace=.56)
    t=read('radio_aperture_profile')
    q=t[(t.radius==2.1)&(t['map']=='y4')]
    a.axhline(0.,color=GREY,lw=.8)
    x=np.arange(4)
    for k,label,col,mark,off in [('near','Near',TEAL,'o',-.09),('projected','Projected',RUST,'s',.09)]:
        rows=[lookup(q,stage=key,field='ap') for key in PROFILES]
        trace(a,rows,x,off,col,mark,label,field=k,se=k+'_se')
    a.set(xticks=x,xticklabels=TICKS,xlabel='Radio veto',ylabel='Compensated y   [10⁻⁹]',
          ylim=(-16,105),xlim=(-.43,3.43))
    a.legend(loc='upper left',fontsize=9.,ncol=2)
    a.set_title('a   Matched LRGs at 2.1′',loc='left',pad=10)
    b.axhline(0.,color=GREY,lw=.9)
    for k,label,col,mark,off in [('disk','Disk',TEAL,'o',-.16),('annulus','Ring',RUST,'s',0.),
                                ('ap','Disk − ring',BLUE,'D',.16)]:
        rows=[lookup(q,stage=key+'_change',field=k) for key in PROFILES[1:]]
        trace(b,rows,np.arange(3),off,col,mark,label,field='mean',se='mean_se')
    b.set(xticks=[0,1,2],xticklabels=TICKS[1:],xlabel='Radio veto',ylabel='Mean change in y   [10⁻⁹]',
           ylim=(-32,36),xlim=(-.45,2.45))
    b.legend(loc='upper center',fontsize=8.7,ncol=3,columnspacing=1.,handletextpad=.25)
    b.set_title('b   Where the change occurs',loc='left',pad=10)
    t=read('radio_aperture_check')
    rows=[]
    full=lookup(q,stage='all',field='ap')
    rows.append(('Base',full.gap,full.gap_se,BLUE))
    for test,label in [('inner','Inner match'),('disjoint','Disjoint'),
                       ('intermediate','Intermediate'),('outside10','Outside 10′')]:
        x=lookup(t,test=test,stage='all',map='y4')
        rows.append((label,x.gap,x.gap_se,TEAL if test!='intermediate' else RUST))
    forest(c,rows,'c   Environmental difference','Near − projected in y   [10⁻⁹]')
    x=read('radio_aperture_paired')
    y=lookup(x,stage='exchange',map='y4')
    rows=[('Base',y.observed,lookup(q,stage='exchange',field='ap').mean_se,BLUE),
          ('Shifted 12′',y.shifted,y.shifted_se,RUST)]
    for test,label in [('no_mutual','No close ID'),('peak15','≥15 mJy'),('outside10','Outside 10′'),('inside10','Inside 10′')]:
        z=lookup(t,test=test,map='y4',stage='exchange')
        rows.append((label,z['mean'],z.mean_se,TEAL))
    forest(d,rows,'d   Disk veto versus ring veto','Difference of mean y responses   [10⁻⁹]')
    save(fig,'radio_aperture')

def randoms():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.137,wspace=.52,hspace=.5)
    t=read('radio_random_profile')
    s=t[(t.field=='ap')&(t['map']=='y4')]
    q=s[(s.radius==2.1)&(s.test=='main')]
    for ax in [a,b,c]:
        ax.axhline(0.,color=GREY,lw=.85)
    for key,label,color,mark,dx in STYLE:
        rows=[lookup(q,sample=key,stage=k) for k in PROFILES]
        trace(a,rows,np.arange(4),dx,color,mark,label)
        rows=[lookup(q,sample=key,stage=k+'_change') for k in PROFILES[1:]]
        trace(b,rows,np.arange(3),dx,color,mark,label)
        rows=[lookup(s,sample=key,stage='D_change',radius=r,test='main') for r in (1.2,2.1,2.4)]
        trace(c,rows,np.arange(3),dx,color,mark,label)
    a.set(xticks=np.arange(4),xticklabels=TICKS,xlabel='Radio veto',ylabel='Compensated y   [10⁻⁹]',
          ylim=(-27,80),xlim=(-.46,3.46))
    a.legend(loc='upper center',fontsize=8.5,ncol=3,columnspacing=1.,handletextpad=.32)
    a.set_title('a   Galaxy and random stacks at 2.1′',loc='left',pad=10)
    b.set(xticks=np.arange(3),xticklabels=TICKS[1:],xlabel='Radio veto',
          ylabel='Change from no veto   [10⁻⁹]',xlim=(-.45,2.45),ylim=(-24.,30.))
    b.set_title('b   Paired changes at 2.1′',loc='left',pad=10)
    c.set(xticks=np.arange(3),xticklabels=['1.2′','2.1′','2.4′'],xlabel='Aperture radius',
          ylabel='Disk-veto change   [10⁻⁹]',xlim=(-.45,2.45),ylim=(-10.,30.))
    c.set_title('c   The residual depends on radius',loc='left',pad=10)
    rows=[]
    for test,label in [('main','Full'),('weight','Weighted'),('half0','Half 1'),('half1','Half 2'),
                       ('west','Shift west'),('east','Shift east')]:
        r=lookup(s,test=test,radius=2.1,sample='random',stage='exchange')
        rows.append((label,r.value,r.se,RUST if test not in ['west','east'] else BLUE))
    forest(d,rows,'d   Randoms, disk veto minus ring veto','Difference of mean y responses   [10⁻⁹]')
    save(fig,'radio_random')


if __name__=='__main__':
    galaxies()
    randoms()
