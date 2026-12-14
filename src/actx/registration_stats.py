"""Z45b. Joint block statistics for predeclared two-axis translation contrasts."""
import numpy as np
import pandas as pd
from . import registration as r
from .measure import sky_blocks

SEED=417294
BOTH=r.MODELS.index('both')


def holm(p):
    p=np.asarray(p)
    k=np.argsort(p)
    x=np.empty(len(p))
    x[k]=np.minimum(1.,np.maximum.accumulate(p[k]*np.arange(len(p),0,-1)))
    return x


def counts(block,y):
    b,j=np.unique(block,return_inverse=True)
    m=np.bincount(j).astype(float)
    x=np.zeros((len(b),)+y.shape[1:])
    np.add.at(x,j,y)
    return b,m,x


def summarize(m,x):
    """Mean and delete-one standard errors. Normalize by all eligible fields."""
    n=len(m)
    if n<3 or np.any(m<=0.):
        raise ValueError('blocks')
    tot=x.sum(axis=0)
    loo=(tot-x)/(m.sum()-m).reshape((-1,)+(1,)*(x.ndim-1))
    se=np.sqrt((n-1.)*np.mean((loo-loo.mean(axis=0))**2,axis=0))
    return tot/m.sum(),se,loo


def bootstrap(m,value,n=19999):
    rng=np.random.default_rng(SEED)
    size=len(m)
    chunks=[]
    for i in range(0,n,1200):
        w=rng.multinomial(size,np.full(size,1./size),size=min(1200,n-i))
        chunks.append((w@value)/(w@m)[:,None])
    return np.concatenate(chunks)


def sign(x,n=199999):
    """Two-sided joint random signs on the full paired block sums."""
    rng=np.random.default_rng(SEED+1)
    x=x[np.any(x!=0.,axis=1)]
    a=np.zeros(x.shape[1],int)
    target=abs(x.sum(axis=0))
    for i in range(0,n,2000):
        s=rng.integers(0,2,size=(min(n-i,2000),len(x)),dtype=np.int8)
        a+=(abs((2.*s-1.)@x)>=target-1.e-11).sum(axis=0)
    return (1.+a)/(1.+n)


def case(out,tag,t,values,where,name,region='east',width=6.,offset=0.,primary=False):
    u=where&(t.west.values==(region=='west'))
    blocks=sky_blocks(t.ra.values[u],t.dec.values[u],width,offset)
    b,m,x=counts(blocks,values[u])
    mean,se,_=summarize(m,x)
    key=dict(catalog=tag,area=region,test=name,fields=int(m.sum()),blocks=len(m),
            nonzero=int(np.any(x!=0.,axis=(1,2)).sum()))
    delta=x[:,BOTH,None,0]-x[:,:,0]
    effect,err,loo=summarize(m,delta)
    for j,item in enumerate(r.MODELS):
        out['scores'].append(dict(**key,model=item,score=mean[j,0],score_se=se[j,0],on=mean[j,1],
             chance=mean[j,2],gain=effect[j],se=err[j],loo_min=loo[:,j].min(),loo_max=loo[:,j].max()))
    if not primary:
        return
    q=np.array([r.MODELS.index(k) for k in r.REFS])
    diff=delta[:,q]
    draws=bootstrap(m,diff)
    p=sign(diff)
    ph=holm(p)
    for i,j in enumerate(q):
        perc=np.percentile(draws[:,i],[.5,2.5,50.,97.5,99.5])
        out['test'].append(dict(**key,against=r.MODELS[j],gain=effect[j],se=err[j],
              loo_min=loo[:,j].min(),loo_max=loo[:,j].max(),reps=len(draws),lo99=perc[0],
              lo95=perc[1],median=perc[2],hi95=perc[3],hi99=perc[4],signs=199999,p=p[i],holm=ph[i]))
    for i,cell in enumerate(b):
        out['blocks'].append(dict(block=cell,fields=int(m[i]),
             **dict(zip(r.MODELS,x[i,:,0])),**dict(zip(['gain_'+k for k in r.REFS],diff[i]))))


def run():
    out=dict(scores=[],test=[],blocks=[])
    t=r.optical_targets()
    main=t.group.isin(r.c.AXES).values
    for tag in ['lrg','elg']:
        z=r.data(t,tag)
        settings=dict(main={},fine=dict(sigma=9.),wide=dict(sigma=20.),
                      weight=dict(survey=True),unique=dict(unique=True),on=dict(control=False))
        store={k:[] for k in settings}
        for model in r.MODELS:
            q=r.project(t,z,model)
            for key,opts in settings.items():
                store[key].append(r.score(q,len(t),**opts))
        arrays={k:np.stack(v,axis=1) for k,v in store.items()}
        for region in ['east','west']:
            for key,value in arrays.items():
                case(out,tag,t,value,main,key,region,
                    primary=(tag=='lrg' and region=='east' and key=='main'))
            for group in [*r.c.AXES,'diagonal','corner']:
                case(out,tag,t,arrays['main'],t.group.values==group,group,region)
            for w,o in [(6,3),(12,0),(18,9)]:
                case(out,tag,t,arrays['main'],main,f'block_{w}_{o}',region,w,o)
    for key,rows in out.items():
        r.p.write('registration_'+key,pd.DataFrame(rows))
    print(pd.DataFrame(out['test']).to_string(index=False))


if __name__=='__main__':
    run()
