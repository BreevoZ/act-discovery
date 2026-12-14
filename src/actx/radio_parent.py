"""Z67. Unknown sky coherence and counts-only reductions in ACT radio stacks."""
import numpy as np
import pandas as pd
from scipy.stats import skew
from . import spatial_reduction as d,radio_shape as r
from .compact import write_csv

rs,z=r.rs,r.z
SCALE=(18,0)
Q=4
P=165
I,J=np.triu_indices(11,1)
CASES=[('base',SCALE,Q,'optimal',.5),('one',SCALE,1,'optimal',.5),
       ('two',SCALE,2,'optimal',.5),('six',SCALE,6,'optimal',.5),
       ('equal',SCALE,Q,'top',.5),('weak',SCALE,Q,'optimal',.25),
       ('strong',SCALE,Q,'optimal',.75),('linear',SCALE,Q,'optimal',1.)]
CASES.extend((f'grid{x}_{y}',(x,y),Q,'optimal',.5)
                for x,y in r.GRID[1:] if (x,y)!=SCALE)


def write(key,rows):
    write_csv(r.s.o.ROOT/'results'/('radio_parent_'+key+'.csv'),pd.DataFrame(rows))


def group(k,scale):
    return r.h.a.c.g.r.region(k,*scale)


def dif(x):
    return x[:,J]-x[:,I]


def data():
    for tag,cut,scale,seed,t in r.samples():
        if scale==(6,0) and cut!='repeat':
            yield tag,cut,t


def diagnoses(tag,t,scale,power):
    k,m,x=t
    parent=group(k,scale)
    y=dif(x)
    c=d.Coherence(parent,m,y,power)
    f0=c.probability(0.)
    vals=dict(test=c.statistic(0.),p_positive=1.-f0,p_negative=f0,
              p15=c.probability(.15),p40=c.probability(.4),
              median=c.inverse(.5),upper=c.inverse(.05),simultaneous=c.inverse(.05/P))
    # Skew and dispersion of standardized residuals. No exclusion based on size.
    e=(y-m[:,None]*(y.sum(axis=0)/m.sum()))/m[:,None]**power
    ranked=np.argsort(m,kind='stable')
    low,high=np.array_split(ranked,2)
    vals['rms_ratio']=np.sqrt(np.mean(e[high]**2,axis=0)/np.mean(e[low]**2,axis=0))
    vals['skew']=skew(e,axis=0,bias=False)
    meta=dict(sample=tag,width=scale[0],offset=scale[1],power=power,
              between=c.g,within=c.n)
    return [dict(**meta,i=i,j=j,**{label:v[u] for label,v in vals.items()})
           for u,(i,j) in enumerate(zip(I,J,strict=True))]


def adjust(rows):
    frame=pd.DataFrame(rows)
    for q in ['positive','negative','15','40']:
        col='p'+('_' if q[0].isalpha() else '')+q
        for g,h in frame.groupby(['width','offset','power']):
            if len(h)!=P:
                raise ValueError('coherence family')
            frame.loc[h.index,'holm_'+q]=rs.holm(h[col].values)
    return frame


def bounds(meta,mean,lo,hi):
    pt=z.features(11,I,J,mean,-mean)
    lb=z.features(11,I,J,lo,-hi)
    ub=z.features(11,I,J,hi,-lo)
    return dict(**meta,**pt,**{'lo_'+k:v for k,v in lb.items()},
                **{'hi_'+k:ub[k] for k in ['distance','depth','peak']})


def check(out,tag,cut,t,case):
    k,m,x=t
    name,scale,q,method,power=case
    parent=group(k,scale)
    a=d.design(parent,m,q,method,power)
    meta=dict(sample=tag,cut=cut,case=name,width=scale[0],offset=scale[1],
              q=q,method=method,power=power,**a.record())
    response=a.response(x)
    y=dif(response)
    mu,se,lo,hi=d.fit(a.load,y,.05/P)
    ref=dif(x).sum(axis=0)/m.sum()
    np.testing.assert_allclose(mu,a.shares@(dif(x)/m[:,None]),atol=1.e-12)
    out['main'].append(bounds(dict(**meta,test='student'),mu,lo,hi))
    if name=='base':
        avg,empty=z.means(a.load**2,response*a.load[:,None],r.SIZE,r.SEED)
        i,j,l,u,rank=z.limits(avg,empty,[.05/P])
        np.testing.assert_equal((i,j),(I,J))
        out['main'].append(bounds(dict(**meta,test='signs'),mu,l[0],u[0]))
        for idx,c in enumerate(k):
            out['weights'].append(dict(sample=tag,cut=cut,cell=c,parent=parent[idx],
                     n=m[idx],w=a.weight[:,idx].sum(),share=a.shares[idx]))
        out['pairs'].extend(dict(sample=tag,cut=cut,i=i,j=j,total_average=ref[b],value=mu[b],
             se=se[b],lower=lo[b],upper=hi[b],sign_low=l[0,b],sign_high=u[0,b],
             size=len(avg)+empty,rank=int(rank[0])) for b,(i,j) in enumerate(zip(I,J,strict=True)))
        if cut=='paired':
            out['balance'].extend(dict(sample=tag,parent=np.unique(parent[a.group[u].astype(bool)]).item(),
                  n=a.group[u]@m,k=a.group[u].sum(),loading=a.load[u],**{
                 f'r{b:02d}':v for b,v in enumerate(response[u])}) for u in range(len(a.load)))


def run():
    out={k:[] for k in ['main','pairs','weights','balance']}
    diag=[]
    for name,cut,t in data():
        if cut=='paired':
            for scale in r.GRID[1:]:
                diag.extend(diagnoses(name,t,scale,.5))
            for power in [.25,.75,1.]:
                diag.extend(diagnoses(name,t,SCALE,power))
        for case in CASES if cut=='paired' else CASES[:1]:
            check(out,name,cut,t,case)
    h=adjust(diag)
    write('coherence',h)
    for k,v in out.items():
        write(k,v)
    print(h[(h.width==18)&(h.offset==0)&(h.power==.5)&(h.i==0)&(h.j==1)].to_string(index=False))
    q=pd.DataFrame(out['main'])
    print(q[(q.case=='base')&(q.cut=='paired')][['sample','parents','kept','effective','test',
                  'depth','lo_depth','lo_distance']].to_string(index=False))


if __name__=='__main__':
    run()
