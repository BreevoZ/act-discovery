"""Z19b. Joint recalculation of location-sensitive decisions and source preferences."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_sky as sh
from .compact import write_csv
from .inference import holm,group_sum
from .velocity_magnitude import sign_test

METHODS=[sh.BASE,'remove_even','remove_both','remove_old','cross_raw','own_primary','perm']
SEED=156303


def contrast(parts):
    # Within each target group, subtract the alternative density tracer from the LRG one.
    ext=sh.LABELS.index(sh.BASE)
    own=sh.LABELS.index('own_primary')
    inverse={}
    for name in sh.d.SAMPLES:
        block,n,x=parts[name]
        np.testing.assert_array_equal(n[:,:,ext],n[:,:,own])
        lrg_source=sh.d.SAMPLES[name][1]=='lrg'
        sign=1 if lrg_source else -1
        inverse[name]=block,n[:,:,ext],sign*(x[:,:,ext]-x[:,:,own])
    for tag,names in sh.POOLS.items():
        inverse[tag]=sh.pool([inverse[k] for k in names])
    inverse['all']=sh.pool([inverse[k] for k in sh.POOLS])
    return inverse


def assess(block,n,x,models,geography):
    n=n.reshape(len(block),-1)
    x=x.reshape(len(block),-1)
    if n.shape!=x.shape or n.shape[1]!=len(models):
        raise ValueError('unaligned tests')
    mu=x.sum(axis=0)/n.sum(axis=0)
    rows=[]
    for width,offset in geography:
        h=sh.merge_blocks(block,width,offset)
        total=group_sum(x,h)
        sizes=group_sum(n,h)
        g=(sizes>0.).sum(axis=0)
        err=np.linalg.norm(total-sizes*mu,axis=0)/n.sum(axis=0)*np.sqrt(g/(g-1.))
        t=mu/err
        up=student.sf(t,g-1)
        two=2.*student.sf(abs(t),g-1)
        sign_u,sign_t=sign_test(total,65535 if width in (6,18) else 16383,SEED)
        for j,row in enumerate(models):
            rows.append(dict(**row,width=width,offset=offset,n=n[:,j].sum(),regions=g[j],
                value=mu[j],se=err[j],t=t[j],upper=up[j],p=two[j],sign_upper=sign_u[j],sign=sign_t[j]))
    return rows


def adjust(t,where,groups,methods):
    for _,rows in t.loc[where].groupby(groups):
        if len(rows)!=4:
            raise ValueError('family')
        for method in methods:
            t.loc[rows.index,method+'_adjusted']=holm(rows[method].values)


def controls(parts):
    # Align both pools at the same original regions for shared sign draws.
    blocks=np.unique(np.concatenate([parts[tag][0] for tag in sh.POOLS]))
    rows=[]
    for m,mask in enumerate(sh.d.MASKS):
        data=[]
        labels=[]
        counts=[]
        for method in METHODS:
            j=sh.LABELS.index(method)
            for tag in sh.POOLS:
                b,n,x=parts[tag]
                for f,field in enumerate(sh.FIELD[:2]):
                    y=np.zeros(len(blocks))
                    c=y.copy()
                    y[np.searchsorted(blocks,b)]=x[:,m,j,f,0]
                    c[np.searchsorted(blocks,b)]=n[:,m,j]
                    data.append(y)
                    counts.append(c)
                    labels.append(dict(sample=tag,mask=mask,method=method,field=field,radius=1.5))
        rows.extend(assess(blocks,np.column_stack(counts),np.column_stack(data),labels,sh.GEO))
    t=pd.DataFrame(rows)
    adjust(t,t.method.isin(METHODS),['mask','method','width','offset'],['upper','sign_upper'])
    return t


def preference(parts):
    rows=[]
    for tag,(b,n,x) in contrast(parts).items():
        for m,mask in enumerate(sh.d.MASKS):
            ids=[0,1,len(sh.FIELD)-1]
            data=x[:,m,ids,:2].reshape(len(b),-1)
            counts=np.broadcast_to(n[:,m,None],data.shape)
            keys=[dict(sample=tag,mask=mask,field=sh.FIELD[j],radius=r) for j in ids for r in sh.d.RADII[:2]]
            geo=sh.GEO if tag=='all' else sh.GEO[:1]
            rows.extend(assess(b,counts,data,keys,geo))
    t=pd.DataFrame(rows)
    where=(t['sample']=='all')&(t.field!='B_minus_T')
    adjust(t,where,['mask','width','offset'],['p','sign'])
    return t


def run():
    parts=sh.load()
    t=controls(parts)
    p=preference(parts)
    baseline=t[(t.method==sh.BASE)&(t['mask']=='main')&(t.width==6)]
    prior=pd.read_csv(sh.d.OUT/'shell_profiles.csv').dropna(subset=['adjusted'])
    cols=['sample','field']
    for new,old in [('value','value'),('se','se'),('upper_adjusted','adjusted')]:
        np.testing.assert_allclose(baseline.set_index(cols)[new].sort_index(),
                                   prior.set_index(cols)[old].sort_index(),rtol=1.e-9)
    print(t[(t.method==sh.BASE)&(t['mask']=='main')].groupby(['sample','field'])[
        ['upper_adjusted','sign_upper_adjusted']].agg(['min','max']))
    print(p[(p['sample']=='all')&(p.width==6)].round(6).to_string(index=False))
    for key,value in [('sensitivity',t),('preference',p)]:
        write_csv(sh.d.OUT/f'shell_{key}.csv',value)


if __name__=='__main__':
    run()
