"""Z141. Separate the overall change from weak information on two individual steps."""
import numpy as np
from .completeness_figures import read, save, lookup, BLUE, RUST, GREY, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout, marker
from .tail_shape_figures import ellipse
from .tail_rank import LEVEL


def run():
    fig, (a,b,c,d) = canvas()
    fig.set_size_inches(11.7,8.55)
    fig.subplots_adjust(left=.125,bottom=.091,right=.964,top=.93,wspace=.45,hspace=.54)
    root = 'sample=="cap" and area=="joint"'
    effects = read('tail_matched_effects').query(root+' and metric=="direct"')
    ya = [('y4_21','2.1′'), ('y4_broad','Broad'), ('cib4_broad','Broad + CIB'), ('triple_broad','Broad + 3')]
    kb = [('k_mv','MV'), ('k_tt','Temperature'), ('k_pol','Polarization'),
          ('k_curl','Curl'), ('k_diff','Difference')]
    for j,(field,_) in enumerate(ya):
        marker(a,lookup(effects,field=field),-j,RUST if j==1 else INK,'s')
    for j,(field,_) in enumerate(kb):
        marker(b,lookup(effects,field=field),-j,BLUE if j<3 else GREY,'o' if j<3 else 'D')
    layout(a,[name for _,name in ya],'a    Reweighting all galaxies','Shift in y   [10⁻⁹]',(-1.,19.))
    layout(b,[name for _,name in kb],'b    Matched convergence aperture','Shift in convergence   [10⁻³]',(-1.35,2.75))
    row = lookup(read('tail_matched_test').query(root),width=6,left='y4_broad',right='k_mv').copy()
    row['critical'] = LEVEL
    for i in range(4):
        for j in range(i,4):
            row[f'cov{i}{j}'] = row[f'v{i}{j}']
    c.axhline(0., c=GREY, lw=.8)
    c.axvline(0., c=GREY, lw=.8)
    ellipse(c,row,0,.1,RUST,'y / 10⁻⁷')
    ellipse(c,row,2,.01,BLUE,'κ / 0.01')
    c.set(xlim=(-.7,1.8), ylim=(-1.35,1.25), xlabel='First change   (2 less 1)',
          ylabel='Second change   (3 less 2)')
    c.set_aspect('equal',adjustable='box')
    c.legend(loc='upper right',fontsize=8.5,handletextpad=.28)
    c.set_title('c    Step directions',loc='left',pad=11.)
    power = read('tail_matched_injection').query('fy==fk')
    for method, label, color, fmt in [('projected','Projected',BLUE,'o'),('full','Full bootstrap',TEAL,'s')]:
        u = power[power.method==method]
        d.errorbar(u.fy,u.rejection*100.,yerr=u.mcse*196.,fmt=fmt+'-',color=color,lw=1.55,ms=5.,
                   capsize=2.5,label=label)
    d.axvline(1.,ls='--',c=GREY,lw=.8,zorder=0)
    d.set(xlim=(-.13,4.15),ylim=(-4.,104.),xticks=[0.,1.,2.,3.,4.],
          xlabel='Multiplier on earlier increments',ylabel='Rejection frequency   [%]')
    d.legend(loc='upper left',fontsize=9.,frameon=True,edgecolor='none',facecolor='white',framealpha=1.)
    d.set_title('d    Sensitivity to a fixed discrepancy',loc='left',pad=11.)
    save(fig,'tail_matched')


if __name__ == '__main__':
    run()
