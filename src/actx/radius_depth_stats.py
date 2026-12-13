"""Z30c. Paired calibrated tests, residual imbalance and Fieller sets."""
import numpy as np
import pandas as pd
from . import radius_depth as d,moving_stats as ms
from .ratios import fieller
from .compact import write_csv
from .inference import group_sum,holm

al,p,a=ms.al,d.p,ms.a
FILES=['support','balance','tests','relative']
FIELDS=ms.Y+['matched']
CHANGE='joint_minus_environment'


def describe(data):
    for j,model in enumerate(d.MODELS):
        w=data['norms'][:,j,0,0]
        keep=w>0.
        n=data['size'][:,j]
        info=data['info'][:,j]
        total=w.sum()
        if keep.sum()<2:
            raise ValueError('no geographic support')
        norm=data['norms'][keep,j,:,0]
        aux=data['stats'][keep,j]/norm[:,:,None]
        stats=data['stats'][:,j].sum(axis=0)/total
        for i,label in enumerate(d.b.SAMPLES):
            count=n[:,i].sum()
            rank=data['rank'][:,j,i].sum(axis=0)/count
            rms=np.sqrt(data['power'][:,j,i].sum(axis=0)/total)
            yield 'support',dict(model=model,population=label,areas=keep.sum(),
               available=data['eligible'][:,j,i].sum(),n=count,norm=total,
               cells=info[keep,4].sum(),largest=w.max()/total,
               effective=total**2/data['norms'][:,j,i,1].sum(),steps=info[:,0].max(),
               peak=info[:,2].max(),pruned=info[:,3].sum(),score=info[:,1].max(),
               initial_gap=info[:,5].max(),achieved=info[:,6].max(),
               rank8=rank[0],rank12=rank[1],rank16=rank[2],rms8=rms[0],rms12=rms[1],rms16=rms[2])
        for h,key in enumerate(d.FEATURES):
            x,y=stats[:,h]
            yield 'balance',dict(model=model,variable=key,galaxy=x,random=y,gap=x-y,
                largest=abs(aux[:,0,h]-aux[:,1,h]).max(),calibrated=(model in ['radial','both'] and h in d.V)
                             or (model=='joint' and h in d.JOINT))


def relative(beta,u):
    """Difference as a signed fraction of the midpoint. Input order real, synthetic."""
    change=np.array([[1.,-1.],[.5,.5]])
    diff,mid=change@beta
    v=u@change.T
    n=len(u)
    cov=v.T@v*n/(n-1.)
    k,l,r=fieller(diff,mid,cov,n)
    h,lb,rb=fieller(diff,mid,cov,n,level=1.-.05/6.)
    return dict(numerator=diff,denominator=mid,se_num=np.sqrt(cov[0,0]),
             se_den=np.sqrt(cov[1,1]),cov=cov[0,1],ratio=diff/mid if mid else np.nan,
             set95=k,left=l,right=r,simultaneous=h,lower=lb,upper=rb)


def comparisons(z):
    for j,model in enumerate(d.MODELS):
        chosen=z['norms'][:,j,0,0]>0.
        if model=='joint':
            chosen&=z['norms'][:,0,0,0]>0.
            np.testing.assert_array_equal(chosen,z['norms'][:,j,0,0]>0.)
        w=z['norms'][chosen,j,0,0]
        val,u,loo=al.matrices(z['matrix'][chosen,j],w)
        delta=(val[0]-val[1],u[:,0]-u[:,1],loo[:,0]-loo[:,1])
        models=[(model,d.b.SAMPLES[i],(val[i],u[:,i],loo[:,i])) for i in range(2)]
        models.append((model,'difference',delta))
        if model=='joint':
            prior=al.matrices(z['matrix'][chosen,0],z['norms'][chosen,0,0,0])
            before=(prior[0][0]-prior[0][1],prior[1][:,0]-prior[1][:,1],prior[2][:,0]-prior[2][:,1])
            models.append(('environment_common','difference',before))
            models.append((CHANGE,'difference',tuple(t-s for s,t in zip(before,delta))))
        for width,offset in a.GEO:
            groups=a.merge_blocks(z['block'][chosen],width,offset)
            for key,label,(mean,infl,leave) in models:
                scores=group_sum(infl,groups)
                for h,filt in enumerate(p.FILTERS):
                    for k,field in enumerate(p.FIELDS):
                        info=dict(model=key,population=label,filter=filt,field=field,
                             width=width,offset=offset,groups=len(scores))
                        yield 'tests',dict(**info,
                             **ms.measure(mean[h,k],scores[:,h,k],leave[:,h,k],'trace'))
            pooled=group_sum(u,groups)
            for h,filt in enumerate(p.FILTERS):
                for field in FIELDS:
                    k=p.FIELDS.index(field)
                    values=(val[:,h,k]*al.TRACE).sum(axis=(-2,-1))
                    err=(pooled[:,:,h,k]*al.TRACE).sum(axis=(-2,-1))
                    yield 'relative',dict(model=model,filter=filt,field=field,width=width,
                             offset=offset,groups=len(pooled),**relative(values,err))


def run():
    z=d.collect(read_only=True)
    out={k:[] for k in FILES}
    for fn in [describe,comparisons]:
        for key,row in fn(z):
            out[key].append(row)
    data={k:pd.DataFrame(rows) for k,rows in out.items()}
    t=data['tests']
    x=t.model.isin(['joint',CHANGE])&t.population.eq('difference')&t.field.isin(ms.Y)
    g=t[x].groupby(['width','offset'])
    if len(g)!=len(a.GEO) or (g.size()!=8).any():
        raise ValueError('test family')
    t.loc[x,'adjusted']=g['two'].transform(holm)
    old=pd.read_csv(d.c.OUT/'radius_balance_tests.csv')
    ref=old[old.method.eq('environment')].rename(columns=dict(method='model',survey='population'))
    test=t[t.model.eq('environment')].merge(ref,on=['model','population','field','filter','width','offset'],
                                           validate='one_to_one')
    if len(test)!=len(ref):
        raise ArithmeticError('missing benchmark')
    np.testing.assert_allclose(test.value_x,test.value_y,atol=1.e-10)
    np.testing.assert_allclose(test.se_x,test.se_y,atol=1.e-10)
    r=data['relative']
    chk=t[t.population.eq('difference')].merge(r,on=['model','field','filter','width','offset','groups'],
                                               validate='one_to_one')
    if len(chk)!=len(r):
        raise ArithmeticError('relative test')
    np.testing.assert_allclose(chk.value,chk.numerator,atol=1.e-11)
    np.testing.assert_allclose(chk.se,chk.se_num,atol=1.e-11)
    print(t[x&t.width.eq(6)][['model','filter','field','value','se','adjusted']].to_string(index=False))
    print(r[r.model.eq('joint')&r.width.eq(6)][['filter','field','ratio','set95','left','right',
                                  'simultaneous','lower','upper']].to_string(index=False))
    for key,v in data.items():
        write_csv(d.c.OUT/f'radius_depth_{key}.csv',v)


if __name__=='__main__':
    run()
