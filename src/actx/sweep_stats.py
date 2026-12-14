"""Z41. Survey-area comparisons over a sweep of mask displacements."""
import numpy as np
import pandas as pd
from . import sweep_model as b
from .inference import group_sum,holm
from .compact import write_csv

x,s,m=b.x,b.s.s,b.m
DRAWS=4999
SEED=313815
FILES=['support','audit','checks','profile','design','primary','shift','leverage']


def audit(z,check):
    for i,block in enumerate(z['block']):
        yield dict(cell=block,circles=int(z['pairs'][i,0,0,0]),error=z['err'][i],
           direct=z['checked'][i],norm=check[0],optical=check[1],observed=check[2],
           predicted=check[3])


def support(z,blocks,area):
    pe=x.x.restrict(z,blocks)['pairs'][:,x.t.CAPS.index(area)]
    for k,f in enumerate(b.FIELDS):
        total,lost,strict=pe[:,k].sum(axis=0)
        yield dict(area=area,field=f,groups=len(pe),pairs=total,drop=lost,strict=strict,
                  loss=lost/total,affected=np.count_nonzero(pe[:,k,1]))


def columns(area,point,score,keys,column):
    se=s.scale(score)
    for j,d in enumerate(b.DESIGNS):
        for i,f in enumerate(b.FIELDS):
            for k,key in enumerate(keys):
                for h,part in enumerate(b.PART):
                    if column=='arcmin' and part in ['edge','clear']:
                        continue
                    idx=j,i,k,h
                    yield dict(area=area,field=f,design=d,groups=len(score),**{column:key},
                               part=part,value=point[idx],se=se[idx])


def reference(area,values):
    y,u=values[:2]
    path=s.OUT/'circle_fields.csv'
    tab=pd.read_csv(path)
    tab=tab[(tab.area==area)&(tab.window=='near_minus_far')&tab.design.isin(b.DESIGNS)&
        tab.field.isin(b.FIELDS)&tab.projection.isin(['same_zero','tag_others'])]
    if len(tab)!=36:
        raise ValueError('old contrasts')
    val=err=0.
    for z in tab.itertuples():
        key='zero' if z.projection=='same_zero' else 'old'
        idx=b.DESIGNS.index(z.design),b.FIELDS.index(z.field),b.NAMES.index(key),b.PART.index(z.part)
        val=max(abs(z.value-y[idx]),val)
        err=max(abs(z.se-s.scale(u[(slice(None),)+idx])),err)
    if max(val,err)>3.e-12:
        raise ValueError(('old scores',val,err))
    return dict(previous=len(tab),old_value=val,old_se=err)


def project(data):
    which=[b.NAMES.index(k) for k in ['old','fresh']]
    reduced=b.reduce(data,b.PROJECT[which])
    return tuple(x0[:,:,1:2] if k>=2 else x0 for k,x0 in enumerate(reduced))


def fit(data,w):
    y=b.fit(data,w)[:,1:,0,:,2]
    return np.stack([y[:,:,1],y[:,:,0]-y[:,:,1]],axis=-1).reshape(len(w),4)


def primary(blocks,data,values):
    # The full residual and the contribution surviving footprint clearance.
    point,u,raw=[b.primary(y) for y in values]
    clear=b.primary(values[0],'clear')
    check=project(data)
    np.testing.assert_allclose(point,fit(check,np.ones((1,len(blocks))))[0],atol=2.e-12)
    for j,(width,offset) in enumerate(s.a.GEO):
        area=s.a.merge_blocks(blocks,width,offset)
        score=group_sum(u,area)
        terms=group_sum(raw,area)
        n=len(score)
        small=tuple(group_sum(x0,area) for x0 in check)
        leave=fit(small,1.-np.eye(n))
        jack=leave.std(axis=0)*np.sqrt(n-1.)
        denom=np.linalg.norm(terms,axis=0)
        tail,adj,details=b.s.probabilities(terms/denom,point/denom,j)
        rng=np.random.default_rng([SEED,j])
        boots=[]
        for c in range(0,DRAWS,256):
            w=rng.multinomial(n,np.full(n,1./n),size=min(256,DRAWS-c))
            boots.append(fit(small,w))
        y=np.concatenate(boots)
        lo,hi=np.quantile(y,[.025,.975],axis=0)
        rows=[]
        for i,(d,key) in enumerate(b.PRIMARY):
            meta=dict(area='west',field='clean',design=d,contrast=key,width=width,offset=offset,groups=n)
            rows.append(dict(**meta,**s.inference(point[i],score[:,i]),clear=clear[i],
                 jack=jack[i],minimum=leave[:,i].min(),maximum=leave[:,i].max(),
                 seed=SEED,draws=len(y),boot=y[:,i].std(ddof=1),low=lo[i],high=hi[i],
                 sign_seed=details['seed'],signs=details['draws'],exact=details['exact'],
                 sign_p=tail[i],joint=adj[i]))
            if j==0:
                for h,cell in enumerate(np.unique(area)):
                    yield 'leverage',dict(**meta,cell=cell,score=score[h,i],term=terms[h,i],leave=leave[h,i])
        for row,adj in zip(rows,holm(np.array([v['p'] for v in rows]))):
            yield 'primary',dict(**row,holm=adj)


def actual(area,raw):
    # Joint maximum over 121 near-zero positions, three selections and both catalogs.
    # Areas overlap. Report each search and a conservative union bound for both.
    _,_,terms=raw
    choose=abs(x.ARC)<=60
    positions=x.ARC[choose]
    y=terms[:,:,:,choose,2].reshape(len(terms),-1)
    scale=np.linalg.norm(y,axis=0)
    z=y/scale
    stat=z.sum(axis=0)
    p,q,details=b.s.probabilities(z,stat,63+x.t.CAPS.index(area))
    for i,u in enumerate(stat):
        j,k,h=np.unravel_index(i,(3,2,len(positions)))
        yield dict(area=area,field=b.FIELDS[k],design=b.DESIGNS[j],arcmin=positions[h],
            groups=len(z),value=y[:,i].sum(),norm=scale[i],u=u,sign=p[i],scan=q[i],
            both=min(1.,q[i]*2.),**details)


def finish(out):
    for key,rows in out.items():
        write_csv(s.OUT/('sweep_'+key+'.csv'),pd.DataFrame(rows))


def run():
    z,old,check=x.collect(read_only=True)
    out={k:[] for k in FILES}
    out['audit'].extend(audit(z,check))
    for area in x.t.CAPS:
        blocks,data=b.select(z,old,area)
        out['support'].extend(support(z,blocks,area))
        raw=b.measure(data)
        values=[b.apply(t) for t in raw]
        out['checks'].append(dict(area=area,**b.audit(data,raw),**reference(area,values)))
        out['profile'].extend(columns(area,*raw[:2],x.ARC,'arcmin'))
        out['design'].extend(columns(area,*values[:2],b.NAMES,'contrast'))
        out['shift'].extend(actual(area,raw))
        if area=='west':
            for key,row in primary(blocks,data,values):
                out[key].append(row)
    print(pd.DataFrame(out['support']).to_string(index=False))
    print(pd.DataFrame(out['primary']).head(4).to_string(index=False))
    finish(out)


if __name__=='__main__':
    run()
