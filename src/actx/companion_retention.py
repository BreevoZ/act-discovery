"""Z59. Preserve the original stratum masses in a paired selection contrast."""
from dataclasses import replace
import numpy as np
import pandas as pd
from . import companion_mask as m,companion_retention_data as a

rs=m.rs
TESTS=['mutual','count_change','flux_change','outside']


def support(h,keep):
    """Same eligible strata and mass before and after a cut. Reweight within each arm."""
    j=h.stratum
    arm=h.arm
    ok=keep[h.row]
    if ok.dtype!=bool:
        raise ValueError('Boolean selection required')
    remaining=np.bincount(2*j+arm,h.weight*ok,minlength=2*len(h.overlap)).reshape(-1,2)
    common=(remaining>0.).all(axis=1)
    if not common.any():
        raise ValueError('empty retention sample')
    target=h.overlap*common

    def population(use,reweight):
        block,ib=np.unique(h.block[use],return_inverse=True)
        w=h.weight[use].copy()
        if reweight:
            w*=h.overlap[j[use]]/remaining[j[use],arm[use]]
        mass=np.bincount(ib,weights=w*(arm[use]==0))
        np.testing.assert_allclose(mass,np.bincount(ib,weights=w*(arm[use]==1)),rtol=1.e-10)
        np.testing.assert_allclose(mass.sum(),target.sum(),rtol=1.e-10)
        n=np.bincount(2*j[use]+arm[use],minlength=2*len(target)).reshape(-1,2)
        return replace(h,row=h.row[use],arm=arm[use],weight=w,block=ib,cells=h.cells[block],
                 mass=mass,strata=common.sum(),sizes=n,overlap=target,stratum=j[use])

    all_rows=population(common[j],False)
    survivors=population(common[j]&ok,True)
    np.testing.assert_equal(all_rows.cells,survivors.cells)
    np.testing.assert_allclose(all_rows.mass,survivors.mass,rtol=1.e-10)
    return all_rows,survivors


def measure(v,n,select=None,value=None):
    """Sparse position contributions returned as signed scores per anchor."""
    if select is None:
        select=(v['dist']<=10.)&v['win']
    row,slot=v['row'][select],v['slot'][select]
    weight=np.ones(len(row)) if value is None else value[select].astype(float)
    center=np.bincount(row,weight*(slot==0),minlength=n)
    off=np.bincount(row,weight*(slot!=0),minlength=n)/8.
    return center,off,center-off


def scores(g,v):
    n=len(g['mask'])
    out={}
    for label,value in [('count',None),('flux',np.minimum(100.,v['flux'])),('total',v['flux'])]:
        center,off,net=measure(v,n,value=value)
        out.update({label:net,label+'_on':center,label+'_off':off})
    return out


def summary(cells,mass,totals):
    if len(cells)!=len(mass) or totals.shape!=(len(cells),2):
        raise ValueError('shape')
    means=totals.sum(axis=0)/mass.sum()
    x=totals[:,0]-totals[:,1]
    value,se,loo=rs.summarize(mass,x)
    return dict(blocks=len(cells),mass=mass.sum(),largest=mass.max()/mass.sum(),
                near=means[0],projected=means[1],delta=value,se=se,
                lo_delete=loo.min(),hi_delete=loo.max())


def stages(h,keep,y,parts=False):
    full,clean=support(h,keep)
    initial=full.aggregate(y)
    final=clean.aggregate(y)
    values=dict(all=initial,retained=final,change=final-initial)
    if parts:
        # Unnormalized contribution of discarded rows at original weights.
        dropped=replace(full,weight=full.weight*(~keep[full.row]))
        values['removed']=-dropped.aggregate(y)
        use=keep[full.row]
        np.testing.assert_equal(full.row[use],clean.row)
        gained=replace(clean,weight=clean.weight-full.weight[use])
        values['normalized']=gained.aggregate(y)
        np.testing.assert_allclose(values['change'],values['removed']+values['normalized'],atol=1.e-10)
    rows=[]
    for case,terms in values.items():
        for i,key in enumerate(y):
            rows.append(dict(stage=case,outcome=key,**summary(full.cells,full.mass,terms[:,:,i])))
    paired={k:(full.cells,full.mass,values['change'][:,:,i]) for i,k in enumerate(y)}
    return rows,paired,(full,clean)


def observations(h,y):
    return h.cells,h.mass,h.totals(y)


def region(cells,width,offset):
    dec=(cells//1000+.5)*6.-90.
    div=np.maximum(1,np.rint(np.cos(np.deg2rad(dec))*60.))
    ra=(cells%1000+.5)*360./div
    return rs.sky_blocks(ra,dec,width,offset)


def inference(data,width=6,offset=0):
    """Same sign for each sky area across endpoints, even with unequal support."""
    if list(data)!=TESTS:
        raise ValueError('family')
    seq={k:(region(b,width,offset),w,x) for k,(b,w,x) in data.items()}
    common=np.unique(np.concatenate([v[0] for v in seq.values()]))
    delta=np.zeros((len(common),len(seq)))
    rows=[]
    for j,(k,(b,w,x)) in enumerate(seq.items()):
        cells,_,tot=rs.counts(b,np.column_stack([w,x]))
        mass=tot[:,0]
        numer=tot[:,1]-tot[:,2]
        info=summary(cells,mass,tot[:,1:])
        delta[np.searchsorted(common,cells),j]=numer
        draws=rs.bootstrap(mass,numer[:,None],n=m.REPS)
        lo,hi=np.percentile(draws,[2.5,97.5])
        rows.append(dict(width=width,offset=offset,outcome=k,**info,lo95=lo,hi95=hi,
                         reps=m.REPS,signs=m.SIGNS))
    p=rs.sign(delta/np.maximum(1.e-12,np.linalg.norm(delta,axis=0)),n=m.SIGNS)
    return [dict(**r,p=v,holm=h) for r,v,h in zip(rows,p,rs.holm(p),strict=True)]

def run():
    q,s,g,v=a.inputs()
    y=scores(g,v)
    h=m.design(q,s)
    keep=(g['mask'][:,0]&12)==0
    field=v['mas']>600000
    away=m.design(q,s,use=field)
    after=m.design(q,s,use=keep)
    paired,change,(base,clean)=stages(h,keep,y,parts=True)
    variants=dict(primary=h,common=base,common_clean=clean,reselected=after,outside=away)
    samples=[dict(population=k,**z.info()) for k,z in variants.items()]
    overall=[]
    for name,z in variants.items():
        overall.extend(dict(population=name,**r) for r in m.profile(z,y)[0])
    data=dict(mutual=observations(h,y['count']),count_change=change['count'],
              flux_change=change['flux'],outside=observations(away,y['count']))
    results=inference(data)
    checks=[]
    for width,offset in [(12,0),(12,6),(18,0),(18,9),(24,0),(24,12)]:
        checks.extend(inference(data,width,offset))
    blocks=[]
    for key,(b,w,x) in data.items():
        blocks.extend(dict(outcome=key,cell=c,mass=z,near=r[0],projected=r[1])
                      for c,z,r in zip(b,w,x,strict=True))
    for key,values in [('sample',samples),('means',overall),('selection',paired),
                       ('blocks',blocks),('test',results),('coarse',checks)]:
        a.write(key,values)
    print(pd.DataFrame(results).to_string(index=False))


if __name__=='__main__':
    run()
