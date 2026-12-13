"""Z30b. Balance tables, overlap-weighted response and paired comparisons."""
import numpy as np
import pandas as pd
from . import radius_balance as b,moving_stats as ms
from .compact import write_csv
from .inference import group_sum,holm

al,p,a=ms.al,b.p,ms.a
FILES=['support','balance','tests']
BASE='environment'
CHANGE='environment_minus_area'


def inventory(z):
    ref=z['balance'][:,0].sum(axis=0)/z['norms'][:,0,0,0].sum()
    sd=np.sqrt(np.mean(ref[:,1]-ref[:,0]**2,axis=0))
    if (sd<=0.).any():
        raise ArithmeticError('invalid covariate reference')
    for j,method in enumerate(b.SELECTIONS):
        n=z['size'][:,j]
        w=z['norms'][:,j,0,0]
        total=w.sum()
        feature=z['balance'][:,j].sum(axis=0)/total
        if not (total>0. and (w>0.).sum()>1):
            raise ValueError('missing balanced design')
        for i,label in enumerate(b.SAMPLES):
            q=n[:,i].sum()
            rank=z['rank'][:,j,i].sum(axis=0)/q
            rms=np.sqrt(z['power'][:,j,i].sum(axis=0)/total)
            yield 'support',dict(method=method,survey=label,groups=(w>0.).sum(),
                 strata=z['cells'][:,j].sum(),eligible=z['eligible'][:,j,i].sum(),
                 n=q,norm=total,effective=total**2/z['norms'][:,j,i,1].sum(),
                 largest=w.max()/total,rank8=rank[0],rank12=rank[1],rank16=rank[2],
                 rms8=rms[0],rms12=rms[1],rms16=rms[2])
        for h,name in enumerate(b.FEATURES):
            x,y=feature[:,0,h]
            yield 'balance',dict(method=method,variable=name,galaxy=x,random=y,sd=sd[h],
                gap=x-y,standardized=(x-y)/sd[h])


def paired(z,j,keep):
    w=z['norms'][keep,j,0,0]
    t=z['matrix'][keep,j]
    val,u,leave=al.matrices(t,w)
    return val[0]-val[1],u[:,0]-u[:,1],leave[:,0]-leave[:,1]


def cases(z):
    for j,name in enumerate(b.SELECTIONS):
        include=z['norms'][:,j,0,0]>0.
        blocks=z['block'][include]
        w=z['norms'][include,j,0,0]
        matrix=z['matrix'][include,j]
        val,u,loo=al.matrices(matrix,w)
        for i,label in enumerate(b.SAMPLES):
            yield name,label,blocks,(val[i],u[:,i],loo[:,i])
        x=paired(z,j,include)
        yield name,'difference',blocks,x
        if name==BASE:
            y=paired(z,0,include)
            yield 'area_common','difference',blocks,y
            yield CHANGE,'difference',blocks,tuple(k-v for k,v in zip(x,y))


def tests(z):
    for method,survey,blocks,(val,u,loo) in cases(z):
        for width,offset in a.GEO:
            score=group_sum(u,a.merge_blocks(blocks,width,offset))
            for i,key in enumerate(p.FILTERS):
                for j,field in enumerate(p.FIELDS):
                    yield dict(method=method,survey=survey,filter=key,field=field,
                       width=width,offset=offset,groups=len(score),
                       **ms.measure(val[i,j],score[:,i,j],loo[:,i,j],'trace'))


def run():
    z=b.collect(read_only=True)
    out={name:[] for name in FILES}
    for name,entry in inventory(z):
        out[name].append(entry)
    out['tests']=list(tests(z))
    data={name:pd.DataFrame(values) for name,values in out.items()}
    x=data['tests']
    main=x.method.isin([BASE,CHANGE])&x.survey.eq('difference')&x.field.isin(ms.Y)
    groups=x[main].groupby(['width','offset'])
    if len(groups)!=len(a.GEO) or (groups.size()!=8).any():
        raise ValueError('paired family')
    x.loc[main,'adjusted']=groups['two'].transform(holm)
    print(data['support'][['method','survey','groups','n','effective','rank16']].to_string(index=False))
    print(x[main&x.width.eq(6)][['method','filter','field','value','se','adjusted']].to_string(index=False))
    for key,t in data.items():
        write_csv(b.c.OUT/f'radius_balance_{key}.csv',t)


if __name__=='__main__':
    run()
