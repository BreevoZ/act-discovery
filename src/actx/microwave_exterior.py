"""Z56. Transfer between areas using only exterior dipole amplitudes."""
import numpy as np
from . import microwave_label as l,microwave_exterior_pixel as e

p,rs=e.p,e.rs
REPS=19999
SEED=165798
T=l.MAPS.index('tsznull')


def select(d,low=4,high=8,condition=None):
    sl=slice(low-e.INNER,high-e.INNER)
    if not (4<=low<high<=12):
        raise ValueError('ring range')
    keep=d['valid'][:,sl].all(axis=1)
    if condition is not None:
        keep&=condition
    sub={name:d[name][keep] for name in ('cell','orient','label','cosine','hit','site')}
    return dict(**sub,image=d['profile'][keep,sl,:,2:])


def components(n):
    return [[],list(range(T,4*n,4)),list(range(4*n))]


def design(d):
    image=d['image']
    n,nring=image.shape[:2]
    z=image/p.SCALES[None,None,:,None]*d['orient'][:,None,None,:]
    z[:,:,:,0]*=d['cosine'][:,None,None]
    x=p.CLASSES@z.reshape(n,-1,2).swapaxes(1,2)
    return [l.design(x,v) for v in components(nring)]


def strata(d):
    x=np.column_stack([d['cell'],d['orient'],d['hit']])
    return np.unique(x,axis=0,return_inverse=True)[1]


def exact(q,y):
    """Conditional expectation and variance for one exchangeability stratum."""
    a=q[:,y]
    z=a-a.mean(axis=0,keepdims=True)
    z-=z.mean(axis=1,keepdims=True)
    return a.mean(axis=1).sum(axis=0),np.sum(z**2,axis=(0,1))/max(1,len(y)-1)


def randomize(q,y,group,reps=REPS,seed=SEED):
    """Permute whole labels, holding geographic and image information fixed."""
    rng=np.random.default_rng(seed)
    null=np.zeros((reps,q.shape[-1]))
    mean=np.zeros(q.shape[-1])
    var=mean.copy()
    variable=0
    code,j,n=np.unique(group,return_counts=True,return_inverse=True)
    for idx in np.split(np.argsort(j,kind='stable'),np.cumsum(n)[:-1]):
        h=q[idx]
        ids=y[idx]
        expected,v=exact(h,ids)
        mean+=expected
        var+=v
        if (ids==ids[0]).all():
            null+=expected
            continue
        variable+=len(ids)
        k=np.arange(len(ids))
        for first in range(0,reps,2048):
            a=null[first:first+2048]
            b=rng.permuted(np.broadcast_to(ids,(len(a),len(ids))),axis=1)
            a+=h[k,b].sum(axis=1)
    return dict(draws=null/len(y),expected=mean/len(y),sd=np.sqrt(var)/len(y),
                groups=len(code),single=(n==1).sum(),variable=variable)


def reference(d,z,reps=REPS):
    q=(z[:,2:]-z[:,:2]).transpose(0,2,1)/l.LOG2
    np.testing.assert_allclose(l.gains(z,d['label']),l.at(q,d['label']),atol=1.e-12)
    return randomize(q,d['label'],strata(d),reps)


def report(out,key,r,b):
    l.diagnostics(out,key,b['label'],r['pred'])
    left,right=(r['n']>0).T
    perm=reference(b,r['pred'])
    for j,against in enumerate(l.MODELS[:2]):
        val=r['mean'][j]
        x=r['loo'][:,j]
        null=perm['draws'][:,j]
        out['test'].append(dict(**key,against=against,train_cells=left.sum(),test_cells=right.sum(),
              shared=(left&right).sum(),bits=val,se=r['error'][j],fixed=r['conditional'][j],
              low_delete=x.min(),high_delete=x.max(),strata=perm['groups'],singleton=perm['single'],
              variable=perm['variable'],reps=REPS,exact_null=perm['expected'][j],exact_sd=perm['sd'][j],
              null=null.mean(),sd=null.std(ddof=1),upper=null.max(),
              p=(1+(null>=val-1.e-12).sum())/(len(null)+1)))
    for k,cell in enumerate(r['cells']):
        out['deletions'].append(dict(**key,cell=cell,train_removed=r['n'][k,0],test_removed=r['n'][k,1],
              count=r['loo'][k,0],temperature=r['loo'][k,1]))
    offset=0
    for name,maps,co in zip(l.MODELS,components(4),r['co'],strict=True):
        for val,j in zip(co,[-3,-2,-1]+maps,strict=True):
            out['coefficients'].append(dict(**key,model=name,
                term=l.LABELS[j+3] if j<0 else l.MAPS[j%4],low=None if j<0 else 4+j//4,
                estimate=val,se=r['se'][offset]))
            offset+=1
    print(key,r['mean'],r['error'],perm['expected'],perm['sd'],flush=True)


def run():
    tags=p.q.rp.TAGS
    d={tag:select(e.collect(tag)) for tag in tags}
    out={key:[] for key in ['metrics','confidence','confusion','coefficients','deletions','test']}
    for i,tag in enumerate(tags):
        source=tags[1-i]
        a,b=d[source],d[tag]
        if np.intersect1d(a['site'],b['site']).size:
            raise ArithmeticError('shared sites')
        key=dict(training=source,tag=tag,train_size=len(a['site']),fields=len(b['site']))
        r=l.transfer(a,b,construct=design)
        report(out,key,r,b)
    assert len(out['test'])==4
    for row,v in zip(out['test'],rs.holm([x['p'] for x in out['test']]),strict=True):
        row['holm']=v
    for key,table in out.items():
        p.a.h.write('exterior_'+key,table)


if __name__=='__main__':
    run()
