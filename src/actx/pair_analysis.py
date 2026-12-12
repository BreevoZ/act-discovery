"""Linear statistics for host and reflected pressure harmonics."""
import argparse
import numpy as np
import pandas as pd
from .fetch import ROOT
from .pair_sky import read,load,statistic
from .surroundings import bin_weights
from .measure import read_sample,sky_blocks
from .robustness import match_catalog
from .inference import group_sum,random_sign_p,summarize,ratio_se,holm


def combine(a,p,z,w):
    """Keep empty anchors in the denominator. w is per pair."""
    v=np.zeros(len(a),complex)
    n=np.zeros(len(a))
    np.add.at(v,p.host.values,w*z)
    np.add.at(n,p.host.values,w)
    return v,n


def result(a,p,z,w,key,m,label,primary=False,subset=None,blocks=None):
    if subset is None:
        subset=np.ones(len(a),bool)
    if blocks is None:
        blocks=a.block.values
    zz,nn=combine(a,p,z,w)
    block=blocks[subset]
    v=zz[subset]
    n=nn[subset]
    selected=subset[p.host.values]&(w!=0)
    u=np.ones(len(v))
    out=summarize(v.real,u,block,draws=9999 if primary else 0)
    out['cross'],out['cross_se']=ratio_se(v.imag,u,block)
    out['counts'],out['counts_se']=ratio_se(n,u,block)
    if n.sum()!=0:
        out['per_excess'],out['per_excess_se']=ratio_se(v.real,n,block)
    if primary:
        out['p']=random_sign_p(group_sum(v.real,block),199999,64621)
    return dict(key=key,variant=label,m=m,pairs=selected.sum(),**out)


def checks(a,p):
    near,fore,back,excess=bin_weights(p.dz.values)
    spec=a.spec.values==1
    x=read_sample()
    idx,_=match_catalog(a.ra.values,a.dec.values,a.z.values,x.RA_XFIT.values,x.DEC_XFIT.values,
                        x.BEST_Z.values,.75*a.theta.values,tol=.04)
    # Keep only one if a pair appears with both orderings. The more massive anchor wins.
    rev=pd.MultiIndex.from_arrays([p.host_id,p.companion_id]).isin(pd.MultiIndex.from_arrays([p.companion_id,p.host_id]))
    once=(~rev)|(p.mass_ratio.values<1)|((p.mass_ratio.values==1)&(p.host_id.values<p.companion_id.values))
    distinct=~p.companion_id.duplicated(keep=False).values
    ratio=p.mass_ratio.values
    yield 'near',near,None
    yield 'front',fore,None
    yield 'back',back,None
    for name,cut in [('once',once),('distinct',distinct),('companion_spec',p.spec.values),
                     ('lower_mass',ratio<1),('higher_mass',ratio>=1),('minor',ratio<.5),
                     ('near_radially',p.radius.values<3.5),('far_radially',p.radius.values>=3.5),
                     ('beyond_4',p.radius.values>=4.)]:
        yield name,excess*cut,None
    yield 'both_spec',excess*p.spec.values,spec
    yield 'both_spec_narrow',bin_weights(p.dz.values,.006)[3]*p.spec.values,spec
    for name,cut in [('anchor_spec',spec),('high_z',a.z.values>=.3),('low_z',a.z.values<.3),
                     ('massive',a.mass.values>=3.),('less_massive',a.mass.values<3.),
                     ('large',a.theta.values>=4),('small',a.theta.values<4),
                     ('other_hosts',idx<0),('prior_hosts',idx>=0)]:
        yield name,excess,cut
    for width in [.01,.03]:
        yield 'tolerance_'+str(width),bin_weights(p.dz.values,width)[3],None


def main(core=False):
    a,p=read()
    variants=list(checks(a,p))
    excess=bin_weights(p.dz.values)[-1]
    rows=[]
    values={}
    for key in (['y'] if core else ['y','y4','cib4','tsznull']):
        h,r=load(a,p,key)
        for m in [1,2,3,4]:
            z=statistic(p,h,r,m)
            values[key,m]=z
            rows.append(result(a,p,z,excess,key,m,'double',primary=key=='y' and m in (1,2)))
            if m>2:
                continue
            for mode in ['host','mirror','inner','inner_host','inner_mirror','outer']:
                rows.append(result(a,p,statistic(p,h,r,m,mode),excess,key,m,mode))
            if key!='y':
                continue
            for name,ww,sel in variants:
                rows.append(result(a,p,z,ww,key,m,name,subset=sel))
            for width in [3,10,16,24]:
                block=sky_blocks(a.ra.values,a.dec.values,width)
                rows.append(result(a,p,z,excess,key,m,'blocks_'+str(width),blocks=block))
    if not core:
        for k1,k0 in [('y4','y'),('cib4','y4')]:
            for m in [1,2]:
                rows.append(result(a,p,values[k1,m]-values[k0,m],excess,k1+'-'+k0,m,'map_difference'))
    out=pd.DataFrame(rows)
    sel=out.p.notna()
    assert sel.sum()==2
    out.loc[sel,'holm_2']=holm(out.loc[sel,'p'])
    if not core:
        out.to_csv(ROOT/'results/reflected.csv',index=False,float_format='%.10g')
    print(out.loc[sel].round(6).to_string(index=False))
    print(out[(out.key=='y')&(out.m<=2)].pivot(index='variant',columns='m',values=['mean','se','cross','cross_se']).round(4).to_string())


if __name__=='__main__':
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument('--core',action='store_true')
    main(q.parse_args().core)
