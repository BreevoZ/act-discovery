"""Z56. Interior exclusion, alignment, actual log gains and radial translation."""
import numpy as np
from .completeness_figures import read,save,INK,GREY,BLUE,TEAL,RUST,lookup
from .microwave_center_figures import TAGS,canvas,paired


def run():
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(wspace=.53,hspace=.56)
    t=read('microwave_exterior_test')
    u=read('microwave_exterior_reduced')
    points={}
    for tag,_,_ in TAGS:
        z=lookup(t,tag=tag,against='count')
        points[tag]=[(z.bits*1000,z.se*1000)]
        for model in ['no_triple','difference','difference_T']:
            q=lookup(u,tag=tag,model=model)
            points[tag].append((q.bits*1000,q.se*1000))
    paired(a,['All maps','Drop triple','Δy','Δy and T'],points,
        'a   Log scores versus counts','Gain   [10⁻³ bits / field]',(0.,))
    t=read('microwave_exterior_checks')
    for tag,_,_ in TAGS:
        points[tag]=[]
        for key in ['main','five','six','outer','rotate','blank']:
            z=lookup(t,tag=tag,case=key)
            points[tag].append((z.alignment*1000,z.alignment_se*1000))
    paired(b,['4–8′','5–8′','6–8′','8–12′','Rotated','Displaced'],points,
         'b   Score relative to label shuffles','Alignment   [10⁻³ bits / field]',(0.,))
    t=read('microwave_exterior_profile')
    t=t[(t.selection=='4to8')&(t.status=='all')&(t.axis=='both')&(t['map']=='y4_minus_cib4')]
    for ax,letter,(tag,col,mark) in zip([c,d],'cd',TAGS):
        v=t[t.tag==tag].sort_values('low')
        ax.axhline(0.,c=GREY,lw=.85)
        for key,name,color,marker,offset in [('parallel','Measured',col,mark,-.07),
                                             ('prediction','Translation',INK,'^',.07)]:
            ax.errorbar(v.low+.5+offset,v[key]*1000,yerr=v[key+'_se']*1960,
              c=color,marker=marker,capsize=2.,ms=5.,lw=1.4,label=name)
        ax.set(xticks=np.arange(4,9),ylabel='Signed Δy dipole   [10⁻⁹]',
               xlabel='Radius   [arcmin]',xlim=(4.,8.),ylim=(-40.,54.))
        ax.set_title(letter+'   '+tag.upper()+' region',loc='left',pad=10)
        ax.legend(loc='upper right',fontsize=9.1)
    a.legend(loc='upper left',bbox_to_anchor=(.01,.46),fontsize=8.7)
    save(fig,'microwave_exterior')


if __name__=='__main__':
    run()
