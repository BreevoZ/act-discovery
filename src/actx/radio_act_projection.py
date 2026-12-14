"""Z84b. Avoid jackknifing an absolute value close to its kink."""
import itertools
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t
from . import radio_act_transfer as h

a,m,b,d,s=h.a,h.m,h.b,h.d,h.s


def gain(x,y):
    """Half the difference of absolute sum and absolute difference."""
    return .5*(abs(y+x)-abs(y-x))


def rectangle(x,y):
    """Project two intervals. On each quadrant the gain is signed min of moduli."""
    if x[0]>x[1] or y[0]>y[1]:
        raise ValueError('endpoint order')
    values=[gain(i,j) for i,j in itertools.product(x,y)]
    if x[0]<=0.<=x[1] or y[0]<=0.<=y[1]:
        values.append(0.)
    return min(values),max(values)


def evaluate(v,fold,coeff):
    z=h.design(v,fold,coeff)
    north=(v.area=='north').values
    out=[]
    for name in b.TASKS:
        y=v[name].values
        for target in [False,True]:
            train=north!=target
            use=~train
            model=m.fit(z['raw'][train],y[train])
            signed=np.array([expit(z[k][use]@model).mean()-y[use].mean()
                            for k in ['raw','sumss']])
            r,w=signed*(1. if target else -1.)
            out.append([r-w,r+w,r,w,abs(r)-abs(w)])
    return np.array(out)


def run():
    c=a.inputs()
    v=b.mask()
    fold,masks=a.splits(v,c)
    full=evaluate(v,fold,a.cross(c,masks,np.ones(len(c.ra),bool)))
    prev=pd.read_csv(d.o.ROOT/'results'/'radio_act_transfer_main.csv')
    pairs=list(itertools.product(b.TASKS,['south','north']))
    out=[]
    for step in b.GRID:
        loc=s.region(v.ra.values,*step)
        ids=np.union1d(loc,s.region(c.ra,*step))
        z=[]
        for i in ids:
            valid=a.trim(c.ra,i,step)
            pick=loc!=i
            z.append(evaluate(v[pick],fold[pick],a.cross(c,masks,valid)))
        se=np.std(z,axis=0)*np.sqrt(len(ids)-1.)
        mult=t.isf(.05/16.,len(ids)-1)
        for j,(task,side) in enumerate(pairs):
            u,w=full[j,:2]
            lo,hi=rectangle(u+np.array([-1.,1.])*se[j,0]*mult,
                            w+np.array([-1.,1.])*se[j,1]*mult)
            val=gain(u,w)
            np.testing.assert_allclose(val,full[j,4],atol=1.e-12)
            if step==b.GRID[0]:
                k=prev[(prev.section==side)&(prev.task==task)&(prev['case']=='sumss')&
                       (prev.metric=='absolute_gain')].iloc[0]
                np.testing.assert_allclose([val,se[j,4]],[k.value,k.se],rtol=0.,atol=1.e-10)
            out.append(dict(task=task,section=side,width=step[0],offset=step[1],regions=len(ids),
                raw=full[j,2],shifted=full[j,3],delta=u,delta_se=se[j,0],
                delta_low=u-mult*se[j,0],delta_high=u+mult*se[j,0],
                sum=w,sum_se=se[j,1],sum_low=w-mult*se[j,1],sum_high=w+mult*se[j,1],
                value=val,se=se[j,4],low=lo,high=hi))
    tab=pd.DataFrame(out)
    h.write_csv(d.o.ROOT/'results'/'radio_act_transfer_projection.csv',tab)
    print(tab.groupby(['task','section']).agg(low=('low','min'),high=('high','max'),
                          delta=('delta_low','min'),overshoot=('sum_low','min')))


if __name__=='__main__':
    run()
