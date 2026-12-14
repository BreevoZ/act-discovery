"""Z67c. Unions of randomization intervals across parent partitions."""
import numpy as np
import pandas as pd
from . import radio_envelope as e
from .compact import write_csv

p=e.p
r=p.r
z=r.z
WIDE=[(30,0),(30,15),(36,0),(36,18)]


def write(key,rows):
    write_csv(r.s.o.ROOT/'results'/('radio_hull_'+key+'.csv'),pd.DataFrame(rows))


def interval(t,scale,seed):
    keys,m,x=r.regroup(*t,scale)
    avg,tie=z.means(m,x,r.SIZE,seed)
    i,j,l,u,ranks=z.limits(avg,tie,[e.LEVEL])
    np.testing.assert_equal((i,j),(p.I,p.J))
    return l[0],u[0],dict(blocks=len(keys),size=len(avg)+tie,rank=ranks[0],empty=tie)


def union(intervals):
    return np.min([v[0] for v in intervals],axis=0),np.max([v[1] for v in intervals],axis=0)


def evaluate(name,cut,t,seed,out,old):
    k,m,x=t
    mu=p.dif(x).sum(axis=0)/m.sum()
    meta=dict(sample=name,cut=cut,seed=seed,components=m.sum())
    grids=e.GRIDS+WIDE if cut=='paired' and seed==r.SEED else e.GRIDS
    intervals=[]
    for scale in grids:
        lo,hi,rec=interval(t,scale,seed)
        intervals.append((lo,hi))
        row=p.bounds(dict(**meta,width=scale[0],offset=scale[1],**rec),mu,lo,hi)
        out['grid'].append(row)
        if scale in e.GRIDS and cut=='paired' and seed==r.SEED:
            z0=old[(old['sample']==name)&(old['case']==cut)&(old.family==p.P)&
                   (old.width==scale[0])&(old.offset==scale[1])]
            if len(z0)!=1:
                raise ValueError('Z66b match')
            for col in ['lo_depth','lo_distance','depth','hi_depth','hi_distance']:
                np.testing.assert_allclose(row[col],z0.iloc[0][col],atol=1.e-10,rtol=1.e-10)
        if scale in [e.GRIDS[-1],(30,15),(36,18)]:
            region=dict(**meta,largest=scale[0],grids=len(intervals))
            low,high=union(intervals)
            out['main'].append(p.bounds(region,mu,low,high))
            if scale==e.GRIDS[-1]:
                out['pairs'].extend(dict(**region,i=i,j=j,value=v,lower=l,upper=u)
                  for i,j,v,l,u in zip(p.I,p.J,mu,low,high,strict=True))


def run():
    old=pd.read_csv(r.s.o.ROOT/'results/radio_shape_main.csv')
    out={k:[] for k in ['grid','main','pairs']}
    for tag,cut,data in p.data():
        evaluate(tag,cut,data,r.SEED,out,old)
        if cut=='paired':
            evaluate(tag,cut,data,r.SEED+989,out,old)
    for k,v in out.items():
        write(k,v)
    t=pd.DataFrame(out['main'])
    print(t[(t.cut=='paired')][['sample','seed','largest','lo_depth','hi_depth','lo_distance']].to_string(index=False))


if __name__=='__main__':
    run()
