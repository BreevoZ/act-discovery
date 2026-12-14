"""Z40c. Fixed-optical additive terms and full nonlinear deletion for the search."""
import numpy as np
from scipy.stats import t as student
from . import bearing_residual as r
from .inference import group_sum,holm

m,b,s,v=r.m,r.b,r.s,r.m.v
SEED=46513
DRAWS=19999
BASELINE=17


def regional(data,sep):
    n,h,l,x,c=data[0]
    l=l-data[1][2]
    x=x-data[1][3]
    angular=sep[...,0,:]-sep[...,1,:]
    c=np.zeros_like(c)
    return n,h,l,x,angular,c


def maps(data,w,fixed):
    n,h,l,x,angular,c=data
    # For fixed optics w only multiplies the bearing residual. For a
    # deletion, refit the denominator and optical vector as well.
    if fixed:
        Z=n.sum(axis=0)[None]
        H=h.sum(axis=0)[None]
    else:
        Z=v.mix(w,n)
        H=v.mix(w,h)
    if Z.min()<=0.:
        raise ValueError('empty reference')
    A=v.normalized(H,Z)
    L,X,ang,C=[v.mix(w,y) for y in [l,x,angular,c]]
    y=m.combine(v.normalized(X-m.trace(A,L),Z),C)
    fields=b.effects(b.compress(y))
    part=[]
    for j in range(b.x.RINGS):
        refs=ang[:,:,:,:,j,:3]
        prod=np.moveaxis(ang[:,:,:,:,j,3:],-2,-3)
        u=v.normalized(prod-m.trace(A,np.swapaxes(refs,-1,-2)),Z)
        t=np.einsum('dk,lw,gukwfm->gudlfm',m.DESIGN,v.ARR,u,optimize=True)
        part.append(b.effects(t))
    return fields,y,np.stack(part,axis=1)


def flatten(metadata,tables):
    values=[]
    fields,y,part=tables
    for row in metadata.itertuples():
        f=m.t.FIELDS.index(row.field)
        d=m.NAMES.index(row.design)
        if row.kind=='matrix':
            idx=list(m.OFFSETS).index(row.gate),d,2,m.column(row.field)+1+list(m.OFFSETS).index(row.tag)
            value=y[(slice(None),)+idx]
        else:
            idx=d,m.WIN.index(row.window),f,b.PROJ.index(row.projection)
            if row.kind=='angles':
                value=part[(slice(None),list(b.x.EDGES).index(row.inner))+idx]
            else:
                assert row.kind=='fields'
                value=fields[(slice(None),)+idx]
        values.append(value)
    return np.stack(values,axis=1)


def build(z,prior,orig,meta):
    terms=[]
    raw=np.zeros((len(orig),len(meta)))
    for area in m.t.CAPS:
        blocks,data,sep=b.terms(z,prior,area)
        pos=np.searchsorted(orig,blocks)
        idx=meta.area.values==area
        reg=regional(data,sep)
        measured=flatten(meta[idx],maps(reg,np.eye(len(blocks)),True))
        expected=meta.value.values[idx]
        np.testing.assert_allclose(measured.sum(axis=0),expected,atol=1.e-13)
        raw[np.ix_(pos,idx)]=measured
        terms.append((idx,pos,reg))
    return terms,raw


def drop(terms,labels,meta):
    cells=np.unique(labels)
    y=np.zeros((len(cells),len(meta)))
    for idx,pos,reg in terms:
        w=(cells[:,None]!=labels[pos][None,:]).astype(float)
        y[:,idx]=flatten(meta[idx],maps(reg,w,False))
    return y


def signs(n,index,draws=DRAWS):
    exact=n<=BASELINE
    num=2**(n-1) if exact else draws
    rng=np.random.default_rng([SEED,index])
    for start in range(0,num,256):
        size=min(num-start,256)
        if exact:
            k=start+np.arange(size)
            code=((k[:,None]>>np.arange(n))&1)
        else:
            code=rng.integers(0,2,(size,n))
        yield 1.-2.*code


def probabilities(z,stat,index):
    # Every column has unit uncentered squared norm. The reference p
    # conditions on these scales for each independent region sign.
    n,d=z.shape
    exact=n<=BASELINE
    cnt=np.zeros(d)
    peak=[]
    mean=[]
    eps=5.e-12
    for w in signs(n,index):
        q=w@z
        cnt+=np.count_nonzero(abs(q)>=abs(stat)-eps,axis=0)
        peak.append(abs(q).max(axis=1))
        mean.append((q*q).mean(axis=1))
    ma,ms=np.concatenate(peak),np.concatenate(mean)
    corr=int(not exact)
    trials=len(ma)+corr
    adjusted=(corr+len(ma)-np.searchsorted(np.sort(ma),abs(stat)-eps,side='left'))/trials
    p=(cnt+corr)/trials
    if (adjusted<p-1.e-10).any() or (p<=0).any():
        raise ArithmeticError('invalid tails')
    meta=dict(seed=SEED,exact=exact,draws=len(ma),max95=np.quantile(ma,.95),
           mean_square=np.mean(stat**2),mean_p=(corr+np.count_nonzero(
                 ms>=np.mean(stat**2)-eps))/trials)
    return p,adjusted,meta


def grid(j,width,offset,orig,support,meta,score,reg,raw):
    group=s.a.merge_blocks(orig,width,offset)
    n=np.array([len(np.unique(group[u])) for u in support.T])
    g=n[(meta.area=='west').values.astype(int)]
    a=group_sum(raw,group)
    du=group_sum(score,group)
    sd=np.linalg.norm(du,axis=0)*np.sqrt(g/(g-1.))
    norm=np.linalg.norm(a,axis=0)
    good=(sd>1.e-14)&(norm>1.e-14)
    idx=meta.loc[good].copy()
    idx['key']=idx.index
    idx['width']=width
    idx['offset']=offset
    idx['groups']=g[good]
    idx['se']=sd[good]
    t=idx.value.values/sd[good]
    idx['t']=t
    idx['p']=2.*student.sf(abs(t),g[good]-1.)
    idx['holm']=holm(idx.p.values)
    ref=a[:,good]/norm[good]
    stat=ref.sum(axis=0)
    ps,adj,info=probabilities(ref,stat,j)
    idx['raw_norm']=norm[good]
    idx['u']=stat
    idx['effective']=1./(ref**4).sum(axis=0)
    idx['flip']=ps
    idx['adjusted']=adj
    leave=drop(reg,group,meta)
    missing=np.zeros_like(leave,dtype=bool)
    parts=np.unique(group)
    inactive=~np.isin(parts,np.unique(group[support[:,1]]))
    missing[np.ix_(inactive,meta.area.values=='west')]=True
    leave[missing]=np.nan
    idx['minimum']=np.nanmin(leave[:,good],axis=0)
    idx['maximum']=np.nanmax(leave[:,good],axis=0)
    delta=leave[:,good]-np.nanmean(leave[:,good],axis=0)
    idx['jack']=np.sqrt(np.nansum(delta**2,axis=0)*(g[good]-1)/g[good])
    chosen=[]
    for key,i in [('largest_t',int(np.argmax(abs(t)))),('smallest_p',int(np.argmin(idx.p.values))),
             ('largest_u',int(np.argmax(abs(stat))))]:
        chosen.append(dict(**idx.iloc[i].to_dict(),chosen=key,**info))
    for k in b.TESTS:
        f,d,h=k
        yes=(idx.area=='full')&(idx.kind=='fields')&(idx.window=='near_minus_far')&(
              idx.field==f)&(idx.design==d)&(idx.projection==h)
        assert yes.sum()==1
        chosen.append(dict(**idx[yes].iloc[0].to_dict(),chosen='primary',**info))
    details=dict(score=du,term=a,leave=leave,group=group)
    return chosen,idx,details


def run():
    z,prior=b.x.collect(read_only=True)
    orig,support,meta,score,_=r.gather(z,prior)
    reg,raw=build(z,prior,orig,meta)
    out=dict(flips=[],sensitivity=[],deletions=[])
    tables=[]
    chosen=set()
    parts=[]
    for j,(width,offset) in enumerate(s.a.GEO):
        best,idx,data=grid(j,width,offset,orig,support,meta,score,reg,raw)
        tables.append(idx)
        parts.append(data)
        chosen.update(x['key'] for x in best[:3])
        out['flips'].extend(best)
        print(width,offset,'t',round(best[0]['t'],3),'sign',best[0]['flip'],'max',best[2]['adjusted'])
    for tab,d in zip(tables,parts):
        rows=tab[tab.key.isin(chosen)].to_dict('records')
        out['sensitivity'].extend(rows)
        for v0 in rows:
            k=v0['key']
            for i,cell in enumerate(np.unique(d['group'])):
                if not np.isfinite(d['leave'][i,k]):
                    continue
                out['deletions'].append(dict(width=v0['width'],offset=v0['offset'],key=k,
                   cell=cell,score=d['score'][i,k],term=d['term'][i,k],leave=d['leave'][i,k]))
    r.a.finish(out)


if __name__=='__main__':
    run()
