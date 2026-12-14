"""Z55b. Checks against geometry, sample selection, spatial and training effects."""
import numpy as np
from . import microwave_label as l,microwave_geography as g

p,rs=l.p,l.rs
REPS=999
SEED=650761


def within(d):
    x=l.candidates(d)
    z=np.full((len(d['label']),3,4),np.nan)
    fold=g.fold_ids(d['cell'])
    for j in range(g.K):
        test=fold==j
        if test.sum()==0:
            raise ValueError('empty geographic fold')
        b=l.train(x,d['label'],~test)
        z[test]=l.predict([u[test] for u in x],b)
    if not np.isfinite(z).all():
        raise ValueError('incomplete cross-fit')
    return z


def floor(z,level):
    prob=np.maximum(np.exp(z),level)
    return np.log(prob/prob.sum(axis=-1,keepdims=True))


def blank(d,k):
    n=d['available'].sum(axis=1)
    return dict(l.subset(d,n>=k),image=d['blank'][n>=k].sum(axis=1)/n[n>=k,None,None])


def altered(d,case,limit=None):
    image=d['image']
    if case=='strict':
        return l.subset(d,d['strict'])
    if case=='tails':
        return l.subset(d,amplitude(image)<=limit)
    if case=='perpendicular':
        return dict(d,image=image[:,:,::-1]*[-1.,1.])
    if case=='swapped':
        return dict(d,image=image[:,:,::-1])
    if case in ('west','north'):
        return dict(d,image=image*([1.,0.] if case=='west' else [0.,1.]))
    if case=='paired':
        return l.subset(d,d['available'].sum(axis=1)>=2)
    if case.startswith('offset'):
        slot=int(case[-1])
        use=d['available'][:,slot]
        return dict(l.subset(d,use),image=d['blank'][use,slot])
    if case.startswith('blank'):
        return blank(d,int(case[-1]))
    if case in ('main','clip','all'):
        return d
    raise KeyError(case)


def amplitude(image):
    return np.max(np.linalg.norm(image,axis=-1)/p.SCALES,axis=1)


def summary(out,key,name,d,z,train=0,cut=None):
    gain=l.gains(z,d['label'])
    code,n,tot=rs.counts(d['cell'],gain)
    mean,se,_=rs.summarize(n,tot)
    acc=(z.argmax(axis=-1)==d['label'][:,None]).mean(axis=0)
    val=-l.true_scores(z,d['label']).mean(axis=0)
    row=dict(**key,case=name,train=train,test=len(z),blocks=len(n),cut=cut,
            count=mean[0],count_se=se[0],temperature=mean[1],temperature_se=se[1],
            bits=val[-1],base_accuracy=acc[0],t_accuracy=acc[1],accuracy=acc[2])
    out['checks'].append(row)


def shuffled(groups,rng,size):
    """Uniform within-cell permutations. Reuse a single row index for all maps and axes."""
    order,start,_=groups
    key=start[None,:]
    idx=np.argsort(key+rng.random((size,len(order))),axis=1)
    z=np.empty_like(idx)
    z[:,order]=order[idx]
    return z


def grouping(cell):
    order=np.argsort(cell,kind='stable')
    _,j,n=np.unique(cell[order],return_inverse=True,return_counts=True)
    return order,j,n


def permute(d,co,rep=REPS):
    """Fixed training. Shuffle raw maps, preserving test location, class and projection."""
    n=len(d['cell'])
    groups=grouping(d['cell'])
    rng=np.random.default_rng(SEED)
    # Linear combination before the shuffle for speed. No site metadata in this step.
    raw=d['image']/p.SCALES[None,:,None]
    vectors=[np.einsum('nma,m->na',raw[:,maps],b[3:]) for maps,b in zip(l.FEATURES,co,strict=True)]
    direction=d['orient']*np.column_stack([d['cosine'],np.ones(n)])
    signs=p.CLASSES[d['label']]
    def score(index):
        values=[]
        for vector,b in zip(vectors,co,strict=True):
            contribution=vector[index]*direction
            intercept=np.r_[b[:3],0.]
            correct=np.einsum('...ia,ia->...i',contribution,signs)+intercept[d['label']]
            denom=np.logaddexp.reduce(contribution@p.CLASSES.T+intercept,axis=-1)
            values.append(np.mean(correct-denom,axis=-1)/l.LOG2)
        return np.stack([values[2]-x for x in values[:2]],axis=-1)
    point=score(np.arange(n))
    null=np.vstack([score(shuffled(groups,rng,min(rep-i,16))) for i in range(0,rep,16)])
    return point,null,groups[-1]


def coarse(d,width,offset):
    row,col=np.divmod(d['site'],p.m.NX)
    return rs.sky_blocks(*p.m.x.coordinates(row,col),width,offset)


def grid_checks(out,key,a,b):
    for width,offset in [(12.,0.),(18.,9.)]:
        cells=tuple(coarse(d,width,offset) for d in [a,b])
        z=l.transfer(a,b,cells)
        for j,ref in enumerate(l.MODELS[:2]):
            out['grids'].append(dict(**key,width=width,offset=offset,against=ref,
              cells=len(z['cells']),gain=z['mean'][j],se=z['error'][j],fixed=z['conditional'][j],
              smallest=z['loo'][:,j].min(),largest=z['loo'][:,j].max()))


def checks(out,key,a,b):
    summary(out,key,'within',b,within(b))
    limit=np.quantile(amplitude(a['image']),.98)
    for case in ['main','strict','tails','perpendicular','swapped','west','north','paired','blank2','blank4',
                 'offset0','offset1','offset2','offset3']:
        u,v=[altered(d,case,limit) for d in (a,b)]
        co=l.train(l.candidates(u),u['label'])
        z=l.predict(l.candidates(v),co)
        size=len(u['site'])
        summary(out,key,case,v,z,size,limit if case=='tails' else None)
        if case=='main':
            summary(out,key,'clip',v,floor(z,.01),size)
            for what in ['perpendicular','swapped','blank2']:
                q=altered(b,what)
                summary(out,key,'apply_'+what,q,l.predict(l.candidates(q),co),size)
            if key['status']=='combined':
                continue
            point,null,n=permute(v,co)
            np.testing.assert_allclose(point,l.gains(z,v['label']).mean(axis=0),atol=1.e-11)
            for j,against in enumerate(l.MODELS[:2]):
                s=null[:,j]
                out['permutation'].append(dict(**key,against=against,test=len(z),cells=len(n),
                     singletons=(n==1).sum(),rep=REPS,observed=point[j],null=s.mean(),
                     std=s.std(ddof=1),maximum=s.max(),p_upper=(1+(s>=point[j]).sum())/(REPS+1)))
    if key['status']!='combined':
        grid_checks(out,key,a,b)
    print(key,flush=True)


def run():
    tags=p.q.rp.TAGS
    data={tag:l.samples(tag) for tag in tags}
    out=dict(grids=[],checks=[],permutation=[])
    for i,tag in enumerate(tags):
        for flag,b in data[tag].items():
            key=dict(tag=tag,status=flag)
            checks(out,key,data[tags[1-i]][flag],b)
    for name,rows in out.items():
        p.a.h.write('label_'+name,rows)


if __name__=='__main__':
    run()
