"""Z21. North-south directional forecast on the optical catalogs."""
from pathlib import Path
from time import monotonic
from collections import namedtuple
import numpy as np
import pandas as pd
from . import shell_balance_data as sd,shell_pair_model as pm
from .compact import signature
from .pair_reference import cached

b,d=sd.b,sd.d
BASE=d.BASE/'pair_forecast'
ACT=d.OUT/'shell_balance_regions.csv'
RIDGE=50.
TEST_DEC=25.
TRAIN_DEC=18.
CHUNK=12


def category(kind,north):
    """Match the tile and assignment class, pooling imaging systems."""
    return kind%10+20*(kind>=20)+50*int(north)


def southern(src,classes,grid,train):
    data=np.zeros((len(train),len(classes),len(grid),4,2),np.int32)
    index={key:i for i,key in enumerate(classes)}
    for j,key in enumerate(train):
        rows=src.by[key]
        if (src.xyz[rows,2]>=np.sin(np.deg2rad(TRAIN_DEC))).any():
            raise ValueError('training overlap')
        tags=category(src.kind[rows],src.cap[key])
        for tag in np.unique(tags):
            chi=np.sort(src.xyz[rows[tags==tag],3])
            data[j,index[tag]]=b.radial_counts(chi,grid,d.k.EDGE)
    return data


class Template:
    def __init__(self,src,win):
        limits=d.linear.radial()(d.WINDOW[win])
        self.first=int(np.floor(limits[0]))
        self.grid=np.arange(self.first,int(np.floor(limits[1]))+1)+.5
        classes=np.unique(np.concatenate([category(src.kind,cap) for cap in set(src.cap.values())]))
        self.index={c:i for i,c in enumerate(classes)}
        train=sorted(k for k in src.by if k//1000<18)
        q=southern(src,classes,self.grid,train)
        keep=q.sum(axis=(1,2,3,4))>0
        self.train=np.array(train)[keep]
        self.p,self.grad=pm.radial(q[keep],RIDGE)
        self.support=q.sum(axis=(0,4))

    def lookup(self,t,labels,cap):
        cols=np.array([self.index[k] for k in category(labels,cap)])
        row=np.floor(t).astype(int)-self.first
        if row.min()<0 or row.max()>=len(self.grid):
            raise ValueError('distance extrapolation')
        return cols,row,self.p[cols[None,:],row[:,None]],self.support[cols[None,:],row[:,None]]

    def influence(self,cols,row,derivative):
        """Sum over targets before contracting against common training areas."""
        sums=np.zeros((*self.p.shape,len(pm.FORECAST)))
        np.add.at(sums,(cols[None,:],row[:,None]),derivative.transpose(0,2,3,1))
        return self.grad.reshape(len(self.train),-1)@sums.reshape(-1,len(pm.FORECAST))


def test_targets(src,ref,window):
    lo,hi=d.linear.radial()(d.WINDOW[window])
    use=((src.xyz[:,2]>np.sin(np.deg2rad(TEST_DEC)))&(src.xyz[:,3]>lo)&(src.xyz[:,3]<hi))
    take={k:ids[use[ids]] for k,ids in src.by.items() if use[ids].any()}
    selected={k:t for k,t in take.items() if len(t)>=100 and len(src.by[k])>=300 and len(ref.by.get(k,()))>=300}
    if len(selected)<10 or min(selected)//1000<19:
        raise ValueError('too few or mixed sky cells')
    return {k:src.xyz[ix] for k,ix in selected.items()},sum(map(len,take.values()))


def calculate(t,src,block,template=None):
    i=src.by[block]
    local=src.xyz[i]
    labels=src.kind[i]
    keys,fine=b.moments(t,local,labels)
    counts=b.coarse(fine)
    del fine
    cap=src.cap[block]
    if template is not None:
        cols,row,mu,n=template.lookup(t[:,3],keys,cap)
    else:
        mu,n=b.external(t[:,3],src.lookup[cap],local[:,3],labels,keys)
    value,derivative=pm.prediction(counts,mu,n)
    result=dict(block=block,n=len(t),nr=len(i),total=value.sum(axis=0))
    if template is not None:
        if (abs(mu)>=1.).any():
            raise ArithmeticError('saturated training fraction')
        result['derivative']=template.influence(cols,row,derivative)
    return result


def check_act(data,reference):
    np.testing.assert_array_equal(data['block'],reference.block.to_numpy())
    np.testing.assert_array_equal(data['n'],reference.n.to_numpy())
    totals=dict(zip(pm.TERMS,data['total'].T))
    for name,old in [('oo','oo'),('ee','ee'),('raw','oe'),('same','self')]:
        np.testing.assert_allclose(totals[name],reference[old],rtol=1.e-9,atol=1.e-8)
    np.testing.assert_allclose(totals['one_field'],reference.oe-reference.external,atol=1.e-7,rtol=1.e-8)


def prepared(name,area,sources):
    key,other,window=d.SAMPLES[name]
    for tag in [key,other]:
        if tag not in sources:
            sources[tag]=sd.source(tag)
    ref=sources[other]
    reference=pd.read_csv(ACT)
    reference=reference[reference['sample']==name].sort_values('block')
    if area=='act':
        tab,groups,_,_=d.targets(name)
        coords=d.k.coords(tab)
        targets={k:coords[groups[k]] for k in reference.block}
        template=None
        initial=len(tab)
        train=np.array([],int)
    elif area=='north':
        targets,initial=test_targets(sources[key],ref,window)
        template=Template(ref,window)
        train=template.train
        if np.intersect1d(sorted(targets),np.r_[reference.block,train]).size:
            raise ValueError('overlapping sky')
    else:
        raise ValueError('area')
    return targets,TermData(ref,template,train,initial,reference)


TermData=namedtuple('TermData','ref template train initial reference')


def collect(areas=('north','act')):
    start=monotonic()
    sources={}
    stamp=signature(Path(__file__),Path(pm.__file__),Path(sd.__file__),
              Path(b.__file__),Path(b.__file__).with_suffix('.cpp'),Path(d.__file__),
              Path(d.k.__file__),Path(d.linear.__file__),Path(d.d.vd.__file__),d.d.DATA/'checksums.json',
              ACT,RIDGE,TRAIN_DEC,TEST_DEC,pm.TERMS,d.k.EDGE,d.k.WEIGHT)
    for name in d.SAMPLES:
        for area in areas:
            folder=BASE/name/area
            header=folder/'header.npz'
            key=signature(stamp,name,area,d.d.vd.path(d.SAMPLES[name][0]))
            inputs=None
            def load_data():
                nonlocal inputs
                if inputs is None:
                    inputs=prepared(name,area,sources)
                return inputs
            def describe():
                target,meta=load_data()
                return dict(block=np.array(sorted(target)),train=meta.train,initial=meta.initial)
            info=cached(header,key,describe)
            blocks=info['block']
            info_key=signature(key,blocks,info['train'])
            parts=[]
            for i in range(0,len(blocks),CHUNK):
                chunk=blocks[i:i+CHUNK]
                def build():
                    target,meta=load_data()
                    np.testing.assert_array_equal(info['train'],meta.train)
                    return d.stack([calculate(target[k],meta.ref,k,meta.template) for k in chunk])
                row=cached(folder/f'block_{i:04d}.npz',signature(info_key,chunk),build)
                np.testing.assert_array_equal(chunk,row['block'])
                parts.append(row)
                if inputs is not None and i%48==0:
                    print(name,area,i+len(chunk),'of',len(blocks),round(monotonic()-start,1),flush=True)
            data={k:np.concatenate([r[k] for r in parts]) for k in parts[0]}
            if area=='act':
                ref=pd.read_csv(ACT)
                check_act(data,ref[ref['sample']==name].sort_values('block'))
            print(name,area,'sites',data['n'].sum(),'of',int(info['initial']),'regions',len(blocks),
                  'training',len(info['train']),round(monotonic()-start,1),flush=True)
            yield name,area,info,data


if __name__=='__main__':
    for _ in collect():
        pass
