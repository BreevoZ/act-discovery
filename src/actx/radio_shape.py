"""Z66b. Simultaneous limits on nonmonotonic paired temperature."""
import numpy as np
import pandas as pd
from . import profile_inversion as z,radio_shell as h
from .compact import write_csv

s,rs=h.s,h.rs
SEED=443276
SIZE=2**19
FAMILIES=[165,660]
GRID=[(6,0),*h.a.c.COARSE]


def write(key,rows):
    write_csv(s.o.ROOT/'results'/('radio_shape_'+key+'.csv'),pd.DataFrame(rows))


def regroup(k,m,x,scale):
    mapped=h.a.c.g.r.region(k,*scale)
    keys,_,b=rs.counts(mapped,np.column_stack([m,x]))
    if scale==(6,0):
        np.testing.assert_equal(k,keys)
    return keys,b[:,0],b[:,1:]


def samples():
    for name in s.b.b.AREAS:
        data=s.collect(name)
        for label,cut,use in h.eligible(data):
            if label not in ['low','bright']:
                continue
            tag=h.a.hname(name,label)
            k,m,v,_,_=h.aggregate(data,use)
            temp=v[:,:,1,:s.NARROW]
            if cut=='main':
                for case,a,grids,seed in [('paired',2,GRID,SEED),('repeat',2,GRID[:1],SEED+100),
                    ('on',0,GRID[:1],SEED),('ref',1,GRID[:1],SEED)]:
                    for scale in grids:
                        yield tag,case,scale,seed,regroup(k,m,temp[:,a],scale)
            else:
                yield tag,cut,GRID[0],SEED,regroup(k,m,temp[:,2],GRID[0])


def analyze(out,tag,case,scale,seed,t,size=SIZE):
    k,m,x=t
    avg,empty=z.means(m,x,size,seed)
    levels=[.05/g for g in FAMILIES]
    i,j,low,high,ranks=z.limits(avg,empty,levels)
    total=len(avg)+empty
    if 3*len(i)!=165:
        raise ValueError('family')
    mu,err,loo=rs.summarize(m,x[:,j]-x[:,i])
    meta=dict(sample=tag,case=case,width=scale[0],offset=scale[1],n=int(m.sum()),blocks=len(k),
             largest=m.max()/m.sum(),size=total,exact=int(2**len(k)<=size),empty=empty,seed=seed)
    if case=='paired' and scale==(6,0):
        for u,n,row in zip(k,m,x,strict=True):
            out['block'].append(dict(sample=tag,cell=u,n=n,**{f't{l:02d}':y for l,y in enumerate(row)}))
    def measure(u,v):
        return z.features(x.shape[1],i,j,u,v)
    central=measure(mu,-mu)
    for family,lo,hi,rank in zip(FAMILIES,low,high,ranks,strict=True):
        stats=dict(**meta,family=family,rank=rank)
        lb,ub=measure(lo,-hi),measure(hi,-lo)
        row=dict(**stats,**central,**{'lo_'+k:u for k,u in lb.items()})
        row.update({'hi_'+k:ub[k] for k in ['rise','fall','distance','depth','peak']})
        out['main'].append(row)
        if scale==(6,0):
            out['pairs'].extend(dict(**stats,i=i[q],j=j[q],value=mu[q],se=err[q],lower=lo[q],upper=hi[q],
                    lo_delete=loo[:,q].min(),hi_delete=loo[:,q].max()) for q in range(len(i)))


def run():
    out={k:[] for k in ['main','pairs','block']}
    for args in samples():
        analyze(out,*args)
    for k,rows in out.items():
        write(k,rows)
    tab=pd.DataFrame(out['main'])
    sel=tab[(tab.width==6)&(tab.family==165)]
    print(sel[['sample','case','distance','lo_distance','depth','lo_depth','lo_left','lo_dip','lo_right']].to_string(index=False))


if __name__=='__main__':
    run()
