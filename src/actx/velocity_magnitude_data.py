"""Z18. Matched velocity slopes by cell, before any temperature inference."""
from pathlib import Path
import numpy as np
from . import velocity_shape_data as d,magnitude as m
from .compact import signature
from .pair_reference import cached

BASE=d.vd.FOLDER/'compact'/'velocity_magnitude'
FIELDS=d.MAPS+['B_minus_T']
LABELS=['raw','within','matched','contrast']
INFO=['selected','matched_n','used_n','strata','overlaps','support','xsum','max_coef',
      'abs_coef','sensitivity_even','sensitivity_z','within_even','within_z','tail_squared']
# Width in |q|, redshift bins per unit z, absolute proxy upper limit, strict, z range.
PLAN={'main':(.2,10,np.inf,False,None),'strict':(.2,10,np.inf,True,None),
      'fine':(.1,10,np.inf,False,None),'wide':(.4,10,np.inf,False,None),
      'mid25':(.2,10,2.5,False,None),'mid2':(.2,10,2.,False,None),
      'fine_z':(.2,20,np.inf,False,None),'low':(.2,10,np.inf,False,(.40,.70)),
      'high':(.2,10,np.inf,False,(.75,1.10))}


def selection(a,q,variant):
    width,zmult,maxq,strict,zlim=PLAN[variant]
    z=a.z.values
    use=(abs(q)>0.)&(abs(q)<maxq)
    if strict:
        use &= a.strict.values
    if zlim:
        use &= (z>zlim[0])&(z<zlim[1])
    if (a.kind.min()<0 or a.kind.max()>=100 or
        not np.isfinite(z).all() or not np.isfinite(q).all()):
        raise ValueError('input')
    strata=np.floor(z*zmult).astype(int)*100+a.kind.values
    return use,strata,width


def region(q,h,z,width):
    b=m.match(q,h,width)
    w=np.stack([b.raw,b.within,b.matched,b.contrast])
    positive=2*h+(q>0)
    info=[len(q),b.matched_n,b.used_n,b.strata,b.overlaps,b.support,b.xsum,
          abs(b.matched).max(),abs(b.matched).sum(),m.sharp(abs(q),h,b.matched),
          m.sharp(z,positive,b.matched),m.sharp(abs(q),h,b.within),
          m.sharp(z,positive,b.within),np.sum(b.matched[abs(q)>=2.5]**2)]
    return w,np.array(info)


def prepare(tag):
    a=d.vd.sample(tag)
    v=d.vp.load(tag,a)
    q=v['score'][:,0]
    if d.vp.COLUMNS[0]!='primary':
        raise ValueError('velocity column')
    b=d.bb.read(tag,a)
    t=d.va.read(tag,a)
    if not (np.isfinite(t).all() and np.isfinite(b).all()):
        raise ValueError('nonfinite microwave measurements')
    return a,q,b,t,v['block']


def build(data,variant):
    a,q,b,t,block=data
    by=a.groupby('block').indices
    use,h,width=selection(a,q,variant)
    n=len(block)
    info=np.zeros((n,len(INFO)))
    total=np.zeros((n,len(LABELS),len(FIELDS),len(d.RADII)))
    gram=np.zeros((n,len(LABELS),len(LABELS)))
    for i,k in enumerate(block):
        ix=by[k]
        j=ix[use[ix]]
        if not len(j):
            continue
        w,info[i]=region(q[j],h[j],a.z.values[j],width)
        sky=np.concatenate((b[j,:,None],t[j],(b[j]-t[j,:,0])[:,:,None]),axis=2)
        total[i]=np.einsum('kn,nrc->kcr',w,sky,optimize=True)
        gram[i]=w@w.T
    if info[:,0].sum()!=use.sum() or (info[:,2]>info[:,1]).any():
        raise AssertionError('population')
    np.testing.assert_allclose(gram[:,0,2],gram[:,2,2],atol=1.e-8)
    np.testing.assert_allclose(gram[:,0,3],info[:,6],atol=1.e-8)
    np.testing.assert_allclose(gram[:,3,3],info[:,5],atol=1.e-8)
    return dict(block=block,info=info,total=total,gram=gram)


def variants(tag):
    if tag not in d.TAGS:
        raise ValueError('tracer')
    return list(PLAN) if tag=='lrg' else ['main','strict']


def series(tag):
    data=None
    base=signature(d.key(tag),Path(__file__),Path(m.__file__),FIELDS,LABELS,INFO,PLAN)
    for case in variants(tag):
        def construct():
            nonlocal data
            if data is None:
                data=prepare(tag)
            return build(data,case)
        z=cached(BASE/f'{tag}_{case}.npz',signature(base,case),construct)
        print(tag,case,'selected/matched/contributing',z['info'][:,:3].sum(axis=0).astype(int),
              'D',round(z['gram'][:,2,2].sum(),2),flush=True)
        yield case,z


if __name__=='__main__':
    for tag in d.TAGS:
        for _ in series(tag):
            pass
