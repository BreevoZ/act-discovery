"""Z62. Selection, common support and angular control plots."""
import numpy as np
from .completeness_figures import read,lookup,save,GREY,TEAL,BLUE,RUST,INK
from .microwave_center_figures import canvas
from .registration_diagnostics import forest

KEY=['ACT_out','ACT_in','X_out','X_in','X_only','X_both']
TICKS=['Outside ACT','Inside ACT','Outside X','Inside X','X only','X with ACT']
EXCHANGE='Disk veto − ring veto   [10⁻⁹]'
PARTS=[('east','East',TEAL,'o'),('west','West',RUST,'s')]


def pair(ax,labels,first,second,title,xlabel,legend,limits=None):
    ax.axvline(0.,ymax=.86,lw=.9,c=GREY,zorder=-2)
    pos=np.arange(len(labels))[::-1]
    for i,(points,col,marker) in enumerate([(first,TEAL,'o'),(second,RUST,'s')]):
        x,e=np.array(points).T*1000.
        ax.errorbar(x,pos+(.12 if i==0 else -.12),xerr=1.96*e,fmt=marker,ms=4.8,
                   color=col,capsize=2.,lw=1.5,label=legend[i])
    ax.set_yticks(pos,labels,fontsize=9.5)
    ax.tick_params(axis='y',length=0)
    ax.set_ylim(-.66,len(labels)+.4)
    if limits:
        ax.set_xlim(*limits)
    ax.spines['left'].set_visible(False)
    ax.set_title(title,loc='left',pad=10)
    ax.set_xlabel(xlabel,labelpad=6)
    ax.legend(loc='upper left',ncol=2,fontsize=9,handletextpad=.3,columnspacing=1.3)


def neighborhoods():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.126,wspace=.56,hspace=.58)
    t=read('radio_cluster_map')
    u=read('radio_cluster_all')
    v=read('radio_cluster_test')
    h=read('radio_cluster_sample')

    def matched(key,stage):
        row=lookup(t,sample=key,stage=stage,field='ap',map='y4')
        return row['mean'],row.mean_se
    def all_rows(key):
        row=lookup(u,sample=key,stage='exchange')
        return row.value,row.se
    pair(a,TICKS,*[[matched(k,name) for k in KEY] for name in ['D_change','A_change']],
         'a   Matched galaxies, western footprint','Change in compensated y   [10⁻⁹]',
         ['Disk veto','Ring veto'])
    pair(b,TICKS,[matched(k,'exchange') for k in KEY],[all_rows(k) for k in KEY],
           'b   Effect of restricting the population',EXCHANGE,['Matched','All eligible'])
    labels=['Inside X','Inside − outside','X only','X only − outside']
    forest(c,[(lab,q.value,q.se,BLUE if i%2 else GREY)
             for i,(lab,q) in enumerate(zip(labels,v.itertuples(),strict=True))],
            'c   Four planned X-ray comparisons','Matched contrast   [10⁻⁹]')
    y=np.arange(len(KEY))[::-1]
    for stage,col,label in [('original','#BFCAD2','Optical overlap'),('all',BLUE,'Shared support')]:
        frac=[]
        for name in KEY:
            q=lookup(h,sample=name,stage=stage)
            frac.append(100.*(q.near_n+q.projected_n)/q.anchors)
        d.barh(y,frac,color=col,label=label,height=.63)
        if stage=='all':
            for j,f in zip(y,frac):
                d.text(f+1.3,j,f'{f:.1f}',va='center',fontsize=8.7,color=INK,bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=.6))
    d.set_yticks(y,TICKS,fontsize=9.5)
    d.tick_params(axis='y',length=0)
    d.set(xlabel='Fraction of all eligible anchors   [%]',xlim=(0,83),ylim=(-.66,len(y)+.4))
    d.legend(loc='upper left',fontsize=8.8,ncol=2,columnspacing=1.,handlelength=1.4)
    d.set_title('d   Common support for both radio cuts',loc='left',pad=10)
    save(fig,'radio_cluster')


def rotation():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.148,wspace=.60,hspace=.55)
    t=read('radio_rotation_main')
    coef=read('radio_rotation_training')
    tr=read('radio_rotation_transfer')
    g=coef[(coef.model=='radius')&(coef.variant=='main')]
    q=t[(t.stage=='exchange')&(t.radius==2.1)&(t['map']=='y4')]
    cuts=['O','B','O-B','H','U','H-U']
    labels=['Galaxies  O','Same veto  B','O − B','Rotations  H','Mixed angles  U','H − U']
    def point(k,h):
        row=lookup(q,sample=k,case=h)
        return row.value,row.se
    pair(a,labels,*[[point(k,h) for h in cuts] for k,l,col,m in PARTS],
            'a   Within 10′ of an ACT center',EXCHANGE,['East','West'])
    for ax in (b,c):
        ax.axhline(0.,lw=.8,c=GREY,zorder=-2)
        ax.axvspan(0.,2.1,color=BLUE,alpha=.065,zorder=-4)
        ax.set(xlim=(0,10),xlabel='Distance to cluster center   [arcmin]')
    for k,label,col,m in PARTS:
        subset=g[g['sample']==k].sort_values('edge')
        edges=np.r_[0.,subset.edge.values]
        mid=.5*(edges[1:]+edges[:-1])
        b.plot(mid,subset.test_profile,marker=m,color=col,ms=4.,lw=1.3,label=label)
        delta=subset.d_count/subset.d_count.sum()-subset.a_count/subset.a_count.sum()
        c.plot(mid,100.*delta,marker=m,color=col,ms=4.,lw=1.3,label=label)
    b.set_ylabel('Rotational mean y   [10⁻⁶]')
    b.set_title('b   Signal before the radio cut',loc='left',pad=10)
    b.legend(loc='upper right',fontsize=9)
    c.set_ylabel('Change in share   [percentage points]')
    c.set_title('c   Disk veto versus ring veto',loc='left',pad=10)
    c.legend(loc='lower right',fontsize=9)
    def predict(tag,model):
        row=lookup(tr,sample=tag,model=model,variant='main',outcome='pred')
        return row.value,row.se
    labels=['Two radial bins','Twelve bins','Bins + ACT S/N','Measured B']
    pair(d,labels,*[[predict(k,key) for key in ['two','radius','score']]+[point(k,'B')]
           for k,label,col,m in PARTS],'d   Cross-region predictions',
           'Radial contribution   [10⁻⁹]',['East','West'],(-141,3.))
    save(fig,'radio_rotation')


if __name__=='__main__':
    neighborhoods()
    rotation()
