"""Z21b. Regional controls with the true target angular and radial distributions."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import shell_condition as sc
from .compact import signature
from .pair_reference import cached

p=sc.p
d=sc.d
b=sc.b
BASE=d.BASE/'condition'
CHUNK=8
NAME='red_high'


def prepare(area,sources):
    targets,meta=p.prepared(NAME,area,sources)
    kinds={}
    if area=='act':
        a,by,_,_=d.targets(NAME)
        for j,t in targets.items():
            ix=by[j]
            np.testing.assert_array_equal(d.k.coords(a.iloc[ix]),t)
            kinds[j]=a.kind.values[ix]
    else:
        lrg=sources['lrg']
        lo,hi=d.linear.radial()(d.WINDOW['high'])
        for j,t in targets.items():
            ix=lrg.by[j]
            a=lrg.xyz[ix]
            ok=(a[:,2]>np.sin(np.deg2rad(p.TEST_DEC)))&(a[:,3]>lo)&(a[:,3]<hi)
            np.testing.assert_array_equal(a[ok],t)
            kinds[j]=lrg.kind[ix[ok]]
    return targets,meta,kinds


def train_contribution(template,cols,row,gradient,split):
    # Contract all target sums at once, preserving the common template across masks.
    mask=split.astype(float)
    v=gradient.transpose(1,3,4,0,2)
    total=np.zeros((*template.p.shape,len(mask),3,2))
    for k,w in enumerate(mask):
        np.add.at(total[:,:,:,k],(cols[None,:],row[:,None]),v*w[:,None,None,None,None])
    result=template.grad.reshape(len(template.train),-1)@total.reshape(-1,len(mask)*3*2)
    return result.reshape(len(template.train),len(mask),3,2).transpose(1,2,3,0)


def region(area,block,t,kind,meta,deep):
    src=meta.ref
    ids=src.by[block]
    s,labels=src.xyz[ids],src.kind[ids]
    keys=np.unique(labels)
    if meta.template is None:
        mu,_=b.external(t[:,3],src.lookup[src.cap[block]],s[:,3],labels,keys)
    else:
        cols,row,mu,_=meta.template.lookup(t[:,3],keys,src.cap[block])
    perm=sc.assignments(t[:,3],kind,(sc.SEED,int(block),int(area=='north')))
    data,grad=sc.calculate(t,s,labels,perm,mu)
    sc.check(t,s,labels,perm,mu,data,grad,[0,1,sc.BROAD+1] if deep else [0])
    mask=sc.splits(kind)
    if area=='act':
        mask=mask[:1]
    total=(mask@data.reshape(len(t),-1)).reshape(len(mask),*data.shape[1:])
    fixed=mask.astype(float)@(perm==perm[:,0,None]).astype(float)
    out=dict(block=block,n=mask.sum(axis=1),nr=len(ids),total=total,fixed=fixed)
    if meta.template is not None:
        out['grad']=train_contribution(meta.template,cols,row,grad,mask)
    return out


def verify(area,info,all_terms):
    original=next(x for x in p.collect((area,)) if x[0]==NAME)
    np.testing.assert_array_equal(original[2]['train'],info['train'])
    base=original[3]
    np.testing.assert_array_equal(all_terms['block'],base['block'])
    np.testing.assert_array_equal(all_terms['nr'],base['nr'])
    np.testing.assert_array_equal(all_terms['n'][:,0],base['n'])
    terms=dict(zip(sc.FIELDS,all_terms['total'][:,0,0].T))
    for name in ['oo','ee','raw','same','single','pair']:
        np.testing.assert_allclose(terms[name],base['total'][:,p.pm.TERMS.index(name)],atol=1.e-9,rtol=1.e-8)
    if area=='north':
        ref=base['derivative'][:,:,[0,2]].transpose(0,2,1)
        np.testing.assert_allclose(all_terms['grad'][:,0,0],ref,atol=1.e-9,rtol=1.e-8)
    else:
        tab=pd.read_csv(p.ACT)
        ref=tab[tab['sample']==NAME].sort_values('block')
        np.testing.assert_allclose(terms['distinct'],ref.distinct,atol=1.e-8,rtol=1.e-8)
        np.testing.assert_allclose(terms['scale'],ref.positive+ref.negative,atol=1.e-8,rtol=1.e-8)


def collect():
    start=monotonic()
    sources={}
    stamp=signature(Path(__file__),Path(sc.__file__),Path(sc.__file__).with_suffix('.cpp'),
        Path(p.__file__),Path(b.__file__),Path(b.__file__).with_suffix('.cpp'),Path(p.pm.__file__),
        Path(p.sd.__file__),Path(d.k.__file__),Path(d.__file__),Path(d.linear.__file__),
        Path(d.d.vd.__file__),d.d.DATA/'checksums.json',p.ACT,d.d.vd.path('lrg'),
        sc.SEED,sc.BROAD,sc.NARROW,d.k.EDGE,d.k.WEIGHT,sc.FIELDS)
    for area in ['north','act']:
        inputs=None
        folder=BASE/area
        key=signature(stamp,area)
        def access():
            nonlocal inputs
            if inputs is None:
                inputs=prepare(area,sources)
            return inputs
        def header():
            t,meta,_=access()
            return dict(block=np.array(sorted(t)),train=meta.train)
        info=cached(folder/'header.npz',key,header)
        blocks=info['block']
        records=[]
        for i in range(0,len(blocks),CHUNK):
            chunk=blocks[i:i+CHUNK]
            def build():
                t,meta,kind=access()
                np.testing.assert_array_equal(info['train'],meta.train)
                return d.stack([region(area,j,t[j],kind[j],meta,k==0) for k,j in enumerate(chunk)])
            part=cached(folder/f'block_{i:04d}.npz',signature(key,chunk,info['train']),build)
            np.testing.assert_array_equal(part['block'],chunk)
            records.append(part)
            if inputs is not None:
                print(area,i+len(chunk),'/',len(blocks),'elapsed',round(monotonic()-start,1),flush=True)
        out={k:np.concatenate([v[k] for v in records]) for k in records[0]}
        verify(area,info,out)
        print(area,'verified',out['n'].sum(axis=0),round(monotonic()-start,1),flush=True)
        yield area,info,out


if __name__=='__main__':
    for _ in collect():
        pass
