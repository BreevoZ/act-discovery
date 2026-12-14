"""Z64. Conditional selection response, compensation and cluster-count influence."""
import numpy as np
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .radio_cluster_figures import pair
from .registration_diagnostics import forest
from .microwave_center_figures import canvas


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.155,wspace=.62,hspace=.55)
    t=read('radio_count_series')
    q=t[(t['map']=='y4')&(t.radius==2.1)]
    for name,lab,col,marker in [('south','South',TEAL,'o'),('north','North',RUST,'s')]:
        for zone in ['D','A']:
            part=q[(q.area==name)&(q.region==zone)]
            h=part[part.term=='delta'].sort_values('rate')
            slope=lookup(part,rate=1.,term='term1').value
            a.plot([0,1],[0,1000.*slope],color=col,ls='--',lw=1.25)
            a.errorbar(h.rate,h.value*1000.,yerr=h.se*1960.,fmt=marker,
                     label=lab if zone=='D' else None,ms=4.2,c=col,capsize=1.8)
    a.axhline(0.,lw=.8,c=GREY)
    a.set(xlim=(0,1.05),xlabel='Probability of keeping each radio entry',
          ylabel='Change in y   [10⁻⁹]',ylim=(-23,31),xticks=[0,.25,.5,.75,1.])
    a.set_title('a   Linear prediction and direct change',loc='left',pad=10)
    a.legend(loc='upper left')
    a.text(.74,25.,'Disk',fontsize=9)
    a.text(.55,-20.,'Ring',fontsize=9)
    r=read('radio_count_test')
    labels=['South, disk','South, ring','North, disk','North, ring']
    def points(family):
        h=r[r.family==family]
        return list(zip(h.value,h.se))
    pair(b,labels,points('linear'),points('adjusted'),'b   Errors on uniform sky',
            'Measured − predicted   [10⁻⁹]',['Count','Variance adjusted'])
    peak=read('radio_count_sensitivity')
    rows=[]
    for label,group,case in [('All','all','O'),('East','east','O'),('West','west','O'),
              ('S/N ≤ 12','snr12','O'),('N ≤ 3','at_most_3','O'),('N ≤ 2','at_most_2','O'),
              ('Radial','main','B'),('Angular','main','residual')]:
        z=lookup(peak,sample=group,case=case)
        rows.append((label,z.value,z.se,BLUE if case=='O' else TEAL))
    forest(c,rows,'c   Joint veto near ACT centers','Measured − count model   [10⁻⁹]')
    t=read('radio_count_partition')
    rows=[]
    for key,label in [('zero','Zero'),('one','One'),('two','Two'),('three','Three'),
                      ('four_plus','Four or more'),('all','Sum')]:
        h=lookup(t,sample='all',case='O',part=key)
        rows.append((label,h.value,h.se,BLUE if key=='all' else RUST))
    forest(d,rows,'d   Contributions by radio count','Contribution to model error   [10⁻⁹]')
    save(fig,'radio_count')


if __name__=='__main__':
    run()
