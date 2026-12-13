"""Z26b. Exact count adjustment and individual ACT aperture and cluster responses."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import cylinder as c,patch_velocity as pv,velocity_square_stats as a
from . import cluster_partition as cp
from .compact import signature
from .pair_reference import cached

m=a.m
OUT=c.OUT
TERMS=['U','V','J']
BASE=c.BASE/'sky'
CASES=['main','strict','outside20','weighted','rich','five','trim','core','count']
OBS=a.OBS+[('any3',3.),('matched3',3.),('unmatched3',3.)]
PRIMARY=[('y4',2.1),('cib4',2.1)]
TRIM={'lrg':36,'elg':21,'cmass':33}


def catalog_sky(tab,cat):
    """Count each sightline once for any qualifying ACT detection."""
    tree=cKDTree(cat.xy)
    p=c.points(tab.ra.values,tab.dec.values)
    z=tab.z.values
    radius=2.*np.sin(1.5*c.ARCMIN)
    nearest=tree.query(p,workers=3)[0]
    clear=nearest>2.*np.sin(10.*c.ARCMIN)
    any3=nearest<radius
    match=np.zeros(len(p),bool)
    pairs=[]
    for start in range(0,len(p),120000):
        data=cKDTree(p[start:start+120000]).sparse_distance_matrix(tree,radius,output_type='ndarray')
        i=data['i'][data['v']<radius]+start
        j=data['j'][data['v']<radius]
        linked=abs(z[i]-cat.z[j])<.03*(1.+z[i])
        match[i[linked]]=True
        pairs.append(np.column_stack([i,j]))
    ij=np.concatenate(pairs)
    np.testing.assert_array_equal(np.flatnonzero(any3),np.unique(ij[:,0]))
    if np.any(match&~any3):
        raise ArithmeticError('catalog incidence')
    return np.column_stack([any3,match,any3&~match]).astype(float),clear,ij


def design(tab,t,case):
    """Additional controls, prior to removing exact count means."""
    n=t[:,0]
    u=t[:,1]-.5
    v=t[:,2]-.5
    fields=[pv.design(tab)]
    if case!='count':
        high=5 if case=='rich' else 3
        interact=3 if case=='rich' else 2
        for k in range(1,high+1):
            values=np.column_stack([u**i*v**(k-i) for i in range(k+1)])
            fields.append(values)
            if k<=interact:
                fields.append(np.log(n[:,None])*values)
    if case=='core':
        core=t[:,6]
        signed=t[:,7]/np.sqrt(n)
        fields.append(np.column_stack([core,core**2,signed,signed**2,t[:,8]/n]))
    return np.column_stack(fields)


def partial(z,x,count,w):
    """FWL on count, continuous controls, then the other two shape columns per area."""
    n=len(count)
    if (x.shape!=(n,3) or w.shape!=(n,) or len(z)!=n or w.min()<=0.
        or not np.isfinite(w).all() or not np.isfinite(x).all() or not np.isfinite(z).all()):
        raise ValueError('projection inputs')
    labels,code=np.unique(count,return_inverse=True)
    indicator=np.eye(len(labels))[code.ravel()]
    size=indicator.T@w
    root=np.sqrt(w)[:,None]
    def centered(v):
        mean=(indicator.T@(v*w[:,None]))/size[:,None]
        return (v-mean[code.ravel()])*root
    zz=centered(z)
    scale=np.linalg.norm(zz,axis=0)
    selected=scale>1.e-10*np.maximum(1.,np.linalg.norm(z*root,axis=0))
    zz=zz[:,selected]/scale[selected]
    xx=centered(x)
    theta,_,rank,sing=np.linalg.lstsq(zz,xx,rcond=1.e-10)
    fit=xx-zz@theta
    gram=fit.T@fit
    condition=np.linalg.cond(gram)
    if not np.isfinite(condition) or condition>1.e8:
        raise ArithmeticError('no remaining rank for a shape term')
    inv=np.linalg.inv(gram)
    d=1./np.diag(inv)
    r=(fit@inv)*d
    net=r*root
    bound=1.e-8*max(1.,np.linalg.norm(r))
    rank+=len(labels)
    if (abs(zz.T@r).max(initial=0.)>bound or abs(indicator.T@net).max()>bound or
       (d<1.e-8).any() or rank+3>n):
        raise ArithmeticError('projection accuracy or rank')
    np.testing.assert_allclose(net.T@x,np.diag(d),atol=bound,rtol=1.e-10)
    np.testing.assert_allclose((r*r).sum(axis=0),d,atol=bound,rtol=1.e-10)
    return dict(rank=rank,nlevels=len(labels),gram=gram,condition=condition,d=d,
               weight=w.sum(),white=(net*net).sum(axis=0),fourth=(net**4).sum(axis=0),
               peak=abs(net).max(axis=0)),net


def fit(tab,t,x,sky,case):
    w=tab.weight.values if case=='weighted' else np.ones(len(t))
    z=design(tab,t,case)
    res,net=partial(z,x,t[:,0],w)
    res.update(n=len(tab),hits=sky[:,-3:].sum(axis=0),score=net.T@sky)
    np.testing.assert_allclose(res['score'][:,-3],res['score'][:,-2:].sum(axis=1),
                               atol=1.e-10,rtol=1.e-10)
    return res


def masks(tab,t,clear,trim):
    n=t[:,0]
    out={key:np.ones(len(tab),bool) for key in CASES}
    out.update(strict=tab.strict.values,outside20=clear,five=n>=5,trim=n<=trim)
    return out


def region(tab,t,x,sky,clear,trim,minimum=c.MIN):
    chosen=masks(tab,t,clear,trim)
    rows=[]
    for key in CASES:
        use=chosen[key]
        if use.sum()<minimum:
            if key=='main':
                raise ValueError('insufficient baseline area')
            rows.append({k:np.zeros_like(y) for k,y in rows[0].items()})
            continue
        rows.append(fit(tab.iloc[use],t[use],x[use],sky[use],key))
    return {key:np.stack([row[key] for row in rows]) for key in rows[0]}


def populations(tag):
    full,ids,tab,t,_,_=c.collect(tag)
    use,block=c.subset(tab,t)
    idx=ids[use]
    tab=tab.loc[use].reset_index(drop=True)
    t=t[use]
    np.testing.assert_array_equal(tab.id,full.id.values[idx])
    if np.quantile(t[:,0],.99)!=TRIM[tag]:
        raise ValueError('trim cutoff')
    return full,idx,tab,t,block


def collect(tag):
    start=monotonic()
    full,idx,tab,t,block=populations(tag)
    cat=cp.Catalogs.read()
    mark,clear,ij=catalog_sky(tab,cat)
    x=c.evaluate(t)
    by=tab.groupby('block').indices
    stamp=signature(Path(__file__),Path(c.ss.__file__),Path(c.ss.__file__).with_suffix('.cpp'),
                    Path(pv.__file__),Path(m.__file__),Path(cp.__file__),c.key(tag),m.v.key(tag),idx,t,
                    block,mark,clear,x,TRIM,CASES,OBS)
    parts=[]
    sky=None
    with ThreadPoolExecutor(max_workers=3) as pool:
        for first in range(0,len(block),c.BATCH):
            batch=block[first:first+c.BATCH]
            def build():
                nonlocal sky
                if sky is None:
                    sky=np.column_stack([m.plate(tag,full)[idx],mark])
                def one(k):
                    i=by[k]
                    return region(tab.iloc[i],t[i],x[i],sky[i],clear[i],TRIM[tag])
                rows=list(pool.map(one,batch))
                print(tag,first+len(batch),len(block),round(monotonic()-start,1),flush=True)
                return dict(block=batch,**{k:np.stack([r[k] for r in rows]) for k in rows[0]})
            parts.append(cached(BASE/tag/f'fit_{first:04d}.npz',signature(stamp,batch),build))
    z={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    np.testing.assert_array_equal(z['block'],block)
    np.testing.assert_array_equal(z['hits'][:,0].sum(axis=0),mark.sum(axis=0))
    num=np.bincount(ij[:,1],minlength=len(cat.xy))
    z.update(clusters=(num>0).sum(),max_hits=num.max(),incidences=len(ij))
    if (not all(np.isfinite(u).all() for u in z.values()) or z['n'][:,0].sum()!=len(t) or
       (z['n'][:,0]<c.MIN).any() or (z['d'][z['n']==0]!=0.).any()):
        raise ArithmeticError('survey support')
    for j,case in enumerate(CASES):
        sel=masks(tab,t,clear,TRIM[tag])[case]
        keep,levels=c.subset(tab,t,mask=sel)
        if z['n'][:,j].sum()!=keep.sum():
            raise ArithmeticError('selection')
        np.testing.assert_array_equal(z['block'][z['n'][:,j]>0],levels)
    print(tag,'centers',len(t),'areas',len(block),'detections',z['clusters'],
          'conditions',z['condition'].max(),flush=True)
    return z


if __name__=='__main__':
    for tag in c.TAGS:
        collect(tag)
