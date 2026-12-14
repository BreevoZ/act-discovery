"""Z58. Lost pixels, source coincidences, sky covariance and radio sensitivity."""
import numpy as np
from .completeness_figures import read,save,GREY,TEAL,RUST,BLUE,lookup
from .microwave_center_figures import canvas
from .registration_diagnostics import forest


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.14,wspace=.57,hspace=.51)
    test=read('companion_mask_test')
    balance=read('companion_mask_balance')
    keys=['pixel','aperture','required','nvss']
    labels=['Central pixel','3.7′ aperture','S center¹','NVSS¹']
    unit='Near − projected per 10,000 galaxies'
    t=np.arange(4)[::-1]
    a.axvline(0.,color=GREY,lw=.9)
    for i,k in zip(t,keys):
        q=lookup(test,outcome=k)
        z=lookup(balance,variable=k)
        a.errorbar(1.e4*q.delta,i+.13,xerr=1.e4*np.array([[q.delta-q.lo95],[q.hi95-q.delta]]),
            fmt='o',color=TEAL,ms=5.6,capsize=2,lw=1.7,label='Matched' if i==3 else None)
        a.scatter(1.e4*z.delta_raw,i-.13,marker='D',s=25,fc='white',ec=RUST,
                  label='Unmatched' if i==3 else None)
    a.set(xlabel=unit,ylim=(-.56,3.54),xlim=(-28.,70.))
    a.set_yticks(t,labels,fontsize=9.6)
    a.tick_params(axis='y',length=0)
    a.spines['left'].set_visible(False)
    a.legend(loc='upper right',fontsize=9)
    a.set_title('a   Mask loss and local associations¹',loc='left',pad=10)
    terms=read('companion_mask_components')
    items=[]
    for k,name,col in [('required','All S centers',BLUE),('joint','With NVSS',TEAL),
                       ('S_only','No NVSS',RUST),('isolated','Isolated S',GREY),('merged','Merged S',GREY)]:
        x=lookup(terms,term=k,outcome='diff')
        items.append((name,x.delta,x.se,col))
    forest(b,items,'b   S centers within 40″',unit,1.e4)
    b.axhline(1.5,lw=.8,c=GREY,alpha=.5)
    p=read('companion_mask_coarse')
    z=p[p.outcome=='required']
    x=np.arange(len(z))
    c.axhline(.05,c=GREY,lw=.9,ls='--')
    c.plot(x,z.holm,'o-',c=BLUE,lw=1.6,ms=5.6,label='S center')
    c.plot(x,p[p.outcome=='nvss'].holm,'s-',c=TEAL,lw=1.6,ms=4.7,label='NVSS')
    c.set(xticks=x,xticklabels=['6','12','12*','18','18*','24','24*'],
          yscale='log',ylim=(1.4e-5,1.),ylabel='Holm-adjusted p',xlabel='Block width in degrees   (* shifted)')
    c.set_title('c   Fixed matches, larger sky blocks',loc='left',pad=10)
    c.legend(loc='center left',fontsize=9)
    check=read('companion_mask_check')
    items=[]
    for k,name,col in [('primary','Primary',TEAL),('disjoint','No reuse²',BLUE),
       ('inner1_2','Inner match',BLUE),('close500','≤ 500 km/s',BLUE),
       ('intermediate','Intermediate',RUST)]:
        r=lookup(check,test=k,outcome='nvss')
        items.append((name,r.delta,r.se,col))
    forest(d,items,'d   NVSS within 20″',unit,1.e4)
    save(fig,'companion_mask')


if __name__=='__main__':
    run()
