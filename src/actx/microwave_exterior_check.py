"""Z56b. Geographic probability shrinkage and tests of score transfer."""
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import log_softmax
from . import microwave_exterior as x,microwave_geography as g
from .microwave_label_check import coarse

l,e,p,rs=x.l,x.e,x.p,x.rs


def strength(d):
    v=np.linalg.norm(d['image']/p.SCALES[None,None,:,None],axis=-1)
    return np.max(v,axis=(1,2))


def variation(d,case,limit=None):
    if case=='outer':
        return x.select(d,8,12)
    if case in ('outer_pair','inner_pair'):
        complete=d['valid'].all(axis=1)
        if case=='inner_pair':
            return x.select(d,4,8,complete)
        return x.select(d,8,12,complete)
    if case in ('five','six'):
        return x.select(d,5 if case=='five' else 6,8)
    if case in ('miss','hit'):
        return x.select(d,condition=d['hit']==(case=='hit'))
    if case in ('blank','paired'):
        valid=d['available'].all(axis=-1)
        n=valid.sum(axis=1)
        k=d['valid'][:,:4].all(axis=1)&(n>=2)
        z=x.select(d,condition=k)
        if case=='blank':
            z['image']=np.einsum('bs,bsrmd->brmd',valid[k].astype(float),d['control'][k])/n[k,None,None,None]
        return z
    z=x.select(d)
    if case=='rotate':
        z['image']=z['image'][...,::-1]*[-1.,1.]
    elif case=='tails':
        return l.subset(z,strength(z)<=limit)
    elif case not in ('main','no_triple','difference','difference_T'):
        raise KeyError(case)
    return z


def design(d,case):
    v=x.design(d)
    if case in ('main','no_triple','difference','difference_T'):
        z=v[-1][:,:,3:].reshape(len(d['label']),4,-1,4)
        if case=='no_triple':
            v[-1]=l.design(z[:,:,:,:3].reshape(len(z),4,-1),list(range(3*z.shape[2])))
        if case.startswith('difference'):
            fx=z[:,:,:,0]-z[:,:,:,2]
            if case=='difference_T':
                fx=np.concatenate([fx,z[:,:,:,1]],axis=-1)
            v[-1]=l.design(fx,list(range(fx.shape[-1])))
    return v


def cross(d,case='main'):
    fold=g.fold_ids(d['cell'])
    z=np.full((len(fold),3,4),np.nan)
    v=design(d,case)
    for j in range(g.K):
        keep=fold!=j
        co=l.train(v,d['label'],keep)
        z[~keep]=l.predict([a[~keep] for a in v],co)
    if not np.isfinite(z).all():
        raise ArithmeticError('incomplete geographic predictions')
    return z


def scaled(z,alpha):
    """Interpolate the logits of the trained count and map models."""
    return log_softmax(z[:,:1]+alpha*(z-z[:,:1]),axis=2)


def shrinkage(z,y):
    """Choose a single slope multiplier against counts with a held-out log score."""
    def loss(t):
        return -l.at(log_softmax(z[:,0]+t*(z[:,2]-z[:,0]),axis=1),y).mean()
    opt=minimize_scalar(loss,bounds=(0.,1.),method='bounded',options=dict(xatol=1.e-7))
    if not opt.success:
        raise RuntimeError(opt.message)
    return min([0.,1.,opt.x],key=loss)


def decomposition(block,d,pred):
    """Log gain against counts as within-stratum concordance and shuffle baseline."""
    gain=l.gains(pred,d['label'])[:,0]
    score=(pred[:,2]-pred[:,0])/l.LOG2
    group=x.strata(d)
    n=np.bincount(group)
    m=np.zeros((len(n),4))
    np.add.at(m,(group,d['label']),1.)
    base=(m[group]*score).sum(axis=1)/n[group]
    values=np.column_stack([gain,base,gain-base])
    _,size,total=rs.counts(block,values)
    return rs.summarize(size,total)[:2]


def record(out,tag,name,d,z,shrink=None):
    avg,se=decomposition(d['cell'],d,z)
    acc=(z.argmax(axis=2)==d['label'][:,None]).mean(axis=0)
    out.append(dict(tag=tag,case=name,fields=len(z),cells=len(np.unique(d['cell'])),
       multiplier=shrink,gain=avg[0],se=se[0],shuffle=avg[1],shuffle_se=se[1],
       alignment=avg[2],alignment_se=se[2],base_accuracy=acc[0],accuracy=acc[2]))


def run():
    tags=p.q.rp.TAGS
    data={tag:e.collect(tag) for tag in tags}
    out,grid=[],[]
    for i,tag in enumerate(tags):
        a,b=data[tags[1-i]],data[tag]
        limit=np.quantile(strength(x.select(a)),.98)
        for case in ['main','five','six','inner_pair','outer_pair','outer','rotate','paired','blank',
                     'tails','miss','hit','no_triple','difference','difference_T']:
            left,right=[variation(d,case,limit) for d in (a,b)]
            model=l.train(design(left,case),left['label'])
            z=l.predict(design(right,case),model)
            record(out,tag,case,right,z)
            if case in ('main','outer','no_triple','difference','difference_T'):
                alpha=shrinkage(cross(left,case),left['label'])
                record(out,tag,case+'_shrink',right,scaled(z,alpha),alpha)
                record(out,tag,case+'_within',right,cross(right,case))
            if case=='main':
                for width,offset in [(12.,0.),(18.,9.)]:
                    cells=[coarse(d,width,offset) for d in (left,right)]
                    r=l.transfer(left,right,cells,x.design)
                    for j,ref in enumerate(l.MODELS[:2]):
                        grid.append(dict(tag=tag,width=width,offset=offset,against=ref,
                            cells=len(r['cells']),gain=r['mean'][j],se=r['error'][j],
                            fixed=r['conditional'][j],low=r['loo'][:,j].min(),high=r['loo'][:,j].max()))
        print(tag,flush=True)
    p.a.h.write('exterior_checks',out)
    p.a.h.write('exterior_grids',grid)


if __name__=='__main__':
    run()
