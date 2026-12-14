"""Z49b. Decompose pair changes by angular range and replace the background."""
import numpy as np
import pandas as pd
from . import radio_flux as f

g,a,s,rp=f.g,f.a,f.s,f.rp


def area(theta):
    return np.sin(np.deg2rad(theta/7200.))**2


def sideband(t,cut=40.,low=60.,high=90.):
    if not 0.<cut<=low<high<=90.:
        raise ValueError('annuli')
    on=t.slot.values==0
    weight=t.sgn.values
    inner=t.rad.values<=cut
    ring=(t.rad.values>low)&(t.rad.values<=high)
    q=area(cut)/(area(high)-area(low))
    return dict(offset=weight*inner,local=on*(inner-q*ring),difference=weight*(inner-q*ring),
                background=weight*ring*q)


def paired(t,w,where=None):
    b=a.sky_blocks(t.ra.values,t.dec.values)
    if where is None:
        where=np.zeros(len(t))
    cells,by,*_=g.products(b,where,t.field.values,t.flux.values<20.,w,t[['act']].values)
    return np.column_stack([by[:,0],by[:,1]-by[:,2]])


def deletion(data):
    tot=data.sum(axis=0)
    return np.concatenate([tot[None],tot-data])


def components(t,w,split=25.):
    q=t.rad.values<=split
    faint=t.flux.values<20.
    need=paired(t,w)
    parts={}
    for left,u in [('in',q),('out',~q)]:
        for right,v in [('in',q),('out',~q)]:
            parts[left+'_'+right]=paired(t,w*np.where(faint,u,v))
    np.testing.assert_allclose(sum(parts.values()),need,atol=1.e-10)
    return parts


def audit(out,tag,t):
    base=sideband(t)
    all=deletion(paired(t,base['offset']))
    if (all[:,0]<=0).any():
        raise ValueError('no matched fluxes')
    total=all[:,1]/all[:,0]
    old=pd.read_csv(g.p.OUT/'radio_flux_test.csv')
    check=old[(old.tag==tag)&(old.mark=='act')].iloc[0]
    np.testing.assert_allclose([all[0,0],total[0]],[check.denominator,check['diff']],rtol=1.e-10)
    for key,w in base.items():
        if key=='background':
            continue
        cases=[('main',None)]
        if key=='offset':
            cases.extend([(i,f.strata(t,i)) for i in ['distance','size','precision','both','all']])
        for name,strata in cases:
            z=deletion(paired(t,w,strata))
            if (z[:,0]<=0).any():
                raise ValueError('no regional support')
            value=z[:,1]/z[:,0]
            out['flux_local'].append(dict(tag=tag,control=key,strata=name,fields=t.field.nunique(),
                 denominator=z[0,0],value=value[0],se=s.lm.jack(value),
                 change=value[0]-total[0],change_se=s.lm.jack(value-total)))
    for split in [15.,20.,25.,30.,35.]:
        for name,v in components(t,base['offset'],split).items():
            p=deletion(v)
            share=p[:,0]/all[:,0]
            contribution=p[:,1]/all[:,0]
            row=dict(tag=tag,split=split,part=name,products=p[0,0],support=p[:,0].min(),
                share=share[0],share_se=s.lm.jack(share),contribution=contribution[0],
                contribution_se=s.lm.jack(contribution))
            if np.all(p[:,0]>0):
                val=p[:,1]/p[:,0]
                row.update(effect=val[0],se=s.lm.jack(val))
            out['flux_parts'].append(row)
    for label,bound in [('all',np.ones(len(t),bool)),('faint',t.flux.values<20.),('bright',t.flux.values>=20.)]:
        for lo,hi in [(0.,15.),(15.,25.),(25.,40.),(40.,60.),(60.,90.)]:
            d=t[bound&(t.rad>lo)&(t.rad<=hi)]
            w=d.sgn.values
            m=d.act.values
            _,by=a.grouped(a.sky_blocks(d.ra.values,d.dec.values),np.column_stack([
                           np.ones(len(d)),w,w*m,(w>0)*m,w>0]))
            z=deletion(by)
            row=dict(tag=tag,group=label,lower=lo,upper=hi,net=z[0,1],on=z[0,4],
                  expected=z[0,4]-z[0,1],marked=z[0,2],unsubtracted=z[0,3]/z[0,4])
            if (z[:,1]>0.).all():
                est=z[:,2]/z[:,1]
                row.update(value=est[0],se=s.lm.jack(est))
            out['flux_radius'].append(row)


def run():
    out=dict(flux_local=[],flux_parts=[],flux_radius=[])
    for tag in rp.TAGS:
        audit(out,tag,g.pairs(tag,limit=90.))
    for k,v in out.items():
        rp.write(k,v)
    print(pd.DataFrame(out['flux_local']).to_string(index=False))


if __name__=='__main__':
    run()
