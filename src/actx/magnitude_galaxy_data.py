"""Regional galaxy-optimal slopes and the orthogonal increments over bin fits."""
from pathlib import Path
import numpy as np
from . import magnitude_galaxy as g,magnitude_selection_data as s
from .compact import signature
from .pair_reference import cached

MODES=['main','strict']
BASE=s.v.BASE/'galaxy'


def build(data,mode,reference):
    d,q,block,sky,optical=data
    by=d.groupby('block').indices
    use,h,width=s.v.selection(d,q,mode)
    shape=(len(block),len(s.MODELS))
    den=np.zeros(shape)
    ranks=np.zeros(shape,int)
    support=np.zeros((len(block),2),int)
    total=np.zeros(shape+(len(s.SKY),2))
    bias=np.zeros(shape+(2,))
    unbalanced=np.zeros((len(block),len(s.MARKS)))
    increment=np.zeros(shape)
    np.testing.assert_array_equal(block,reference['block'])
    for i,k in enumerate(block):
        j=by[k]
        j=j[use[j]]
        if not len(j):
            continue
        a=s.survey(d.iloc[j])
        e=optical[j]
        z=d.z.values[j]
        w,ranks[i],free,take=g.optimal(q[j],h[j],z,a,e,width)
        b,_,_=g.p.project(q[j],h[j],z,a,e,width)
        np.testing.assert_allclose(b.T@b,reference['gram'][i],atol=1.e-8)
        np.testing.assert_allclose((w*b).sum(axis=0),(b*b).sum(axis=0),atol=1.e-7,rtol=1.e-8)
        increment[i]=((w-b)**2).sum(axis=0)
        support[i]=take.sum(),free
        den[i]=(w*w).sum(axis=0)
        total[i]=(w.T@sky[j].reshape(len(j),-1)).reshape(total.shape[1:])
        marks=g.p.signed(q[j],np.column_stack([a,e]))
        unbalanced[i]=w[:,-1]@marks
        truth=.035*q[j]+(a[:,5]-.83)*np.sign(q[j])-.33*e[:,2]+4.*z+.58*abs(q[j])
        np.testing.assert_allclose(w[:,-1]@truth,.035*den[i,-1],atol=1.e-7)
        for u,x in enumerate(w.T):
            bias[i,u]=g.p.m.sharp(abs(q[j]),h[j],x),g.p.m.sharp(z,2*h[j]+(q[j]>0),x)
        if (i+1)%36==0:
            print(mode,i+1,'of',len(block),'peak nuisance raw residual',abs(unbalanced[:i+1]).max(),flush=True)
    if abs(unbalanced).max()>1.e-6:
        raise ArithmeticError('incomplete nuisance removal')
    np.testing.assert_allclose(den-increment,reference['gram'].diagonal(axis1=1,axis2=2),atol=1.e-7,rtol=1.e-8)
    return dict(block=block,den=den,ranks=ranks,support=support,total=total,
                bias=bias,unbalanced=unbalanced,increment=increment)


def collect():
    data=None
    for mode,ref in s.collect():
        if mode not in MODES:
            continue
        key=signature(Path(__file__),Path(g.__file__),s.BASE/f'{mode}.npz',s.MODELS,mode)
        def construct():
            nonlocal data
            if data is None:
                data=s.prepare()
            return build(data,mode,ref)
        z=cached(BASE/f'{mode}.npz',key,construct)
        print(mode,'D',z['den'].sum(axis=0).round(1),'contributing',z['support'][:,0].sum(),flush=True)
        yield mode,z,ref


if __name__=='__main__':
    for _ in collect():
        pass
