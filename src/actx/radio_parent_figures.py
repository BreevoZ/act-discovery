"""Z67. Exposure choices, correlation tests and loss of detection power."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas


def intervals(ax,y,labels,col,title):
    ax.axvline(0.,lw=.8,c=GREY)
    for i,r in enumerate(y):
        center=r.depth
        ax.errorbar(center,len(y)-1-i,xerr=[[center-r.lo_depth],[r.hi_depth-center]],
                 fmt='o',color=col[i],ms=5,lw=1.45,capsize=2.)
    ax.set_yticks(np.arange(len(y))[::-1],labels,fontsize=9.2)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0)
    ax.set(ylim=(-.62,len(y)-.38),xlabel='Maximum depth   [μK]')
    ax.set_title(title,loc='left',pad=10)


def chart():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.117,wspace=.51,hspace=.59)
    r=read('radio_parent_coherence')
    view=r[(r.width==18)&(r.offset==0)&(r.power==.5)]
    for key,label,col in [('nvss_bright','NVSS',TEAL),('sumss_bright','SUMSS',RUST)]:
        q=view[view['sample']==key]
        a.plot(np.arange(len(q))+1,np.sort(q.simultaneous),color=col,lw=1.8,label=label)
    for v in [.15,.4]:
        a.axhline(v,c=GREY,ls='--',lw=.8)
    a.set(xlabel='Contrast rank within bright sample',ylabel='Shared variance upper limit',
        ylim=(0,.61))
    a.legend(loc='upper left',ncol=2,fontsize=8.7)
    a.set_title('a   Coherence within 18° parents',loc='left',pad=10)
    m=read('radio_parent_main')
    v=m[(m.cut=='paired')&(m.test=='student')&(m['sample']=='nvss_bright')]
    cases=['one','two','base','six','equal','grid12_0','grid24_0']
    labels=['q = 1','q = 2','q = 4','q = 6','Top four','12° grid','24° grid']
    items=[lookup(v,case=key) for key in cases]
    x=np.arange(len(items))
    b.barh(x[::-1],100.*np.array([z.kept/z.sources for z in items]),color='#BDC9D4',
           label='Kept',height=.67)
    b.barh(x[::-1],100.*np.array([z.effective/z.sources for z in items]),color=TEAL,
           label='Effective',height=.38)
    b.set_yticks(x[::-1],labels,fontsize=9.2)
    b.set(xlim=(0,100),ylim=(-.6,len(x)+.51),xlabel='Fraction of bright NVSS counts   [%]')
    b.tick_params(axis='y',length=0)
    b.legend(loc='upper left',ncol=2,fontsize=8.5)
    b.set_title('b   Components contributing to the fit',loc='left',pad=10)
    intervals(c,items,labels,[TEAL]*4+[GREY]+[BLUE]*2,'c   Projected NVSS estimates')
    s=read('radio_parent_sim')
    z=s[(s.amplitude==0.)&(s['sample']=='nvss_bright')]
    modes=['independent','shared15','shared40','shift','wide','skew']
    pos=np.arange(len(modes))
    d.axhline(5./3.,ls='--',lw=.9,c=GREY)
    for name,lab,col,dx in [('unmerged','6° cells',RUST,-.18),('projected','Projection',TEAL,.18)]:
        vals=[lookup(z,model=mode,method=name)['any'] for mode in modes]
        d.bar(pos+dx,np.array(vals)*100.,width=.35,color=col,label=lab)
    d.set_xticks(pos,['Indep.','15%','40%','Shift','Wide','Skew'],fontsize=8.4)
    d.set(ylabel='Any false contrast   [%]',xlabel='Noise model',ylim=(0,90))
    d.legend(loc='upper left',ncol=1,fontsize=8.75)
    d.set_title('d   What if the boundary is wrong?',loc='left',pad=10)
    save(fig,'radio_parent')


def comparison():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.136,wspace=.46,hspace=.62)
    def paired(key):
        q=read(key)
        return q[(q['sample']=='nvss_bright')&(q.cut=='paired')]
    v=paired('radio_envelope_main')
    m=paired('radio_hull_main')
    z=paired('radio_hull_grid')
    select=[lookup(v,model=key) for key in ['18_0_0.5','grids']]
    select.extend([lookup(z,seed=443276,width=18,offset=0)])
    select.extend(lookup(m,seed=443276,largest=j) for j in [24,30,36])
    intervals(a,select,['Gaussian 18°','Gaussian six','Signs 18°','Signs six','Signs eight','Signs ten'],
             [RUST]*2+[TEAL]*4,'a   Bright NVSS with all components')
    g=paired('radio_envelope_grid')
    for i,j,lab,col,dx in [(0,1,'Inner',BLUE,-.105),(1,5,'Outer',RUST,.105)]:
        q=g[(g.power==.5)&(g.i==i)&(g.j==j)]
        b.errorbar(np.arange(len(q))+dx,np.abs(q.value),yerr=q.width,fmt='o',color=col,
                label=lab,capsize=2.,ms=4.2)
    b.axhline(0.,lw=.8,c=GREY)
    b.set_xticks(np.arange(6),['12/0','12/6','18/0','18/9','24/0','24/12'],fontsize=8.4)
    b.set(ylabel='Excess above trough   [μK]',xlabel='Width / offset   [deg]',ylim=(-.86,5.25))
    b.legend(ncol=2,loc='upper left',fontsize=8.6,handletextpad=.25)
    b.set_title('b   Gaussian bounds by partition',loc='left',pad=10)
    s=read('radio_envelope_sim')
    t=read('radio_hull_sim')
    modes=['independent','shared15','shared40','shift','wide','skew','large']
    pos=np.arange(len(modes))
    for lab,q,method,col,dx in [('Gaussian',s[s['sample']=='nvss_bright'],'grids',RUST,-.18),
                             ('Signs',t,'grids',TEAL,.18)]:
        h=q[(q.amplitude==2.)&(q.method==method)]
        rate=[lookup(h,model=k).trough for k in modes]
        c.bar(pos+dx,100.*np.array(rate),width=.35,color=col,label=lab)
    c.set(ylim=(0,130),yticks=[0,25,50,75,100],ylabel='Trough detected   [%]',xlabel='Noise model')
    c.set_xticks(pos,['Indep.','15%','40%','Shift','Wide','Skew','36°'],fontsize=8.3)
    c.legend(loc='upper left',ncol=2,fontsize=8.5)
    c.set_title('c   Recovery of an injected 2 μK trough',loc='left',pad=10)
    modes=['independent','shared40','shift','wide','large','smooth12','smooth30','skew']
    pos=np.arange(len(modes))
    for lab,method,col,dx in [('Signs 18°','fixed',BLUE,-.145),('Signs six','grids',TEAL,.145)]:
        h=t[(t.amplitude==0.)&(t.method==method)]
        f=[lookup(h,model=k) for k in modes]
        q=np.array([r['any'] for r in f])*100.
        err=np.maximum(0.,np.array([q-100.*np.array([r.any_lo for r in f]),
                                   100.*np.array([r.any_hi for r in f])-q]))
        d.errorbar(pos+dx,q,yerr=err,fmt='o',color=col,label=lab,capsize=1.7,ms=4.2)
    d.axhline(5./3.,ls='--',c=GREY,lw=.9)
    d.set(ylabel='Any false contrast   [%]',xlabel='Noise model')
    d.set_xticks(pos,['Indep.','40%','Shift','Wide','36°','G12','G30','Skew'],fontsize=8.1)
    d.legend(loc='upper left',ncol=2,fontsize=8.2,handletextpad=.3,columnspacing=.8)
    d.set_title('d   Boundary and shape stress tests',loc='left',pad=10)
    save(fig,'radio_envelope')


if __name__=='__main__':
    chart()
    comparison()
