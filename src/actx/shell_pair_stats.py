"""Z21. Direction forecasts, intersection tests and regional template errors."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_pair_data as pdm
from .shell_balance_optics import PREDICT
from .cmass_moments import GEO,merge_blocks
from .inference import group_sum,holm
from .compact import write_csv

OUT=pdm.d.OUT
pm=pdm.pm
MODELS=['paired','linear','one_field']


def components(z,sign):
    """Target terms and training derivatives before the common normalization."""
    v=dict(zip(pm.TERMS,z['total'].T))
    n=len(z['n'])
    if 'derivative' in z:
        grad=z['derivative'].sum(axis=0).T
    else:
        grad=np.zeros((len(pm.FORECAST),0))
    g=dict(zip(pm.FORECAST,grad))
    empty=np.zeros(grad.shape[1])
    pairs={}
    for key in ['raw','same','distinct']:
        pairs[key]=v[key],empty
    pairs['diag_prediction']=v['single'],g['single']
    pairs['diag_residual']=v['same']-v['single'],-g['single']
    pairs['pair_prediction']=v['pair'],g['pair']
    pairs['pair_residual']=v['distinct']-v['pair'],-g['pair']
    for model in MODELS:
        if model=='one_field':
            forecast,delta=v[model],g[model]
        else:
            key='pair' if model=='paired' else 'linear_pair'
            forecast=v['single']+v[key]
            delta=g['single']+g[key]
        residual=v['raw']-forecast
        pairs[model+'_prediction']=forecast,delta
        pairs[model+'_residual']=residual,-delta
        pairs[model+'_plus']=.5*sign*v['raw']+residual,-delta
        pairs[model+'_minus']=.5*sign*v['raw']-residual,delta
    design=np.column_stack([a for a,b in pairs.values()])
    train=np.column_stack([b for a,b in pairs.values()])
    denom=np.sqrt(v['oo'].sum()*v['ee'].sum())
    mu=design.sum(axis=0)/denom
    scale=.5*(v['oo']/v['oo'].sum()+v['ee']/v['ee'].sum())
    influence=design/denom-scale[:,None]*mu
    if n!=len(influence):
        raise ValueError('unaligned sample')
    np.testing.assert_allclose(influence.sum(axis=0),0.,atol=1.e-10)
    return list(pairs),mu,influence,train/denom


def sizes(h,x):
    n=len(np.unique(h))
    if n<=1:
        raise ValueError('empty area')
    return n,x*np.sqrt(n/(n-1))


def errors(test,train,x,y,width,offset):
    h=merge_blocks(test,width,offset)
    a,u=sizes(h,x)
    se0=np.linalg.norm(group_sum(u,h),axis=0)
    if not len(train):
        return a,0,a-1,se0,se0,np.zeros_like(se0)
    k=merge_blocks(train,width,offset)
    b,v=sizes(k,y)
    # Do not assume that a coarse group cannot include both target and training cells.
    se1=np.linalg.norm(group_sum(v,k),axis=0)
    se=np.linalg.norm(group_sum(np.vstack([u,v]),np.r_[h,k]),axis=0)
    return a,b,min(a,b)-1,se,se0,se1


def evaluate(name,area,info,z,tables):
    sign=PREDICT[name]
    meta=dict(sample=name,area=area,direction=sign)
    keys,mu,x,y=components(z,sign)
    v=dict(zip(pm.TERMS,z['total'].sum(axis=0)))
    tables['support'].append(dict(**meta,total=int(info['initial']),n=z['n'].sum(),regions=len(x),
        training=len(y),sources=z['nr'].sum(),missing=v['missing']/v['weight'],
        saturated=v['saturated']/v['weight'],unidentified=v['opposite_abs']/v['pair_abs']))
    if len(y):
        for role,block,arr in [('measurement',info['block'],x),('training',info['train'],y)]:
            for b,terms in zip(block,arr):
                tables['regions'].append(dict(sample=name,role=role,block=b,**{
                    key:terms[keys.index(key)] for key in ['raw','paired_prediction','paired_residual',
                                                          'linear_residual','one_field_residual']}))
    for width,offset in (GEO if area=='north' else [(6.,0.)]):
        a,b,df,se,p0,p1=errors(info['block'],info['train'],x,y,width,offset)
        if (se<=0.).any() or not np.isfinite(se).all():
            raise ArithmeticError('invalid uncertainty')
        zt=mu/se
        block=dict(**meta,width=width,offset=offset,regions=a,training=b,df=df)
        for j,key in enumerate(keys):
            row=dict(**block,term=key,value=mu[j],se=se[j],test_only=p0[j],train_only=p1[j],
                     t=zt[j],p=2.*student.sf(abs(zt[j]),df),upper=student.sf(zt[j],df))
            if key=='raw':
                row['forecast_p']=student.sf(sign*zt[j],df)
            tables['estimates'].append(row)
        r=keys.index('raw')
        for model in MODELS:
            i=keys.index(model+'_plus')
            j=keys.index(model+'_minus')
            k=keys.index(model+'_residual')
            f=keys.index(model+'_prediction')
            share=mu[f]/mu[r]
            dx=(x[:,f]-share*x[:,r])/mu[r]
            dy=(y[:,f]-share*y[:,r])/mu[r]
            err=errors(info['block'],info['train'],dx[:,None],dy[:,None],width,offset)[3].item()
            tables['accuracy'].append(dict(**block,model=model,raw=mu[r],predicted=mu[f],
                residual=mu[k],fraction=share,delta_se=err,abs_remaining=abs(mu[k]/mu[r]),
                plus_t=zt[i],minus_t=zt[j],joint_p=student.sf(min(zt[i],zt[j]),df)))


def adjust(t,sub,key):
    for _,rows in t[sub&(t.area=='north')].groupby(['width','offset']):
        if len(rows)!=4:
            raise ValueError('family')
        t.loc[rows.index,'adjusted']=holm(rows[key].values)


def run():
    tables={name:[] for name in ['support','estimates','accuracy','regions']}
    for args in pdm.collect():
        evaluate(*args,tables)
    t=pd.DataFrame(tables['estimates'])
    a=pd.DataFrame(tables['accuracy'])
    adjust(t,t.term=='raw','forecast_p')
    adjust(t,t.term=='paired_residual','p')
    for model in MODELS:
        adjust(a,a.model==model,'joint_p')
    tables['estimates']=t
    tables['accuracy']=a
    for key,rows in tables.items():
        write_csv(OUT/f'shell_forecast_{key}.csv',pd.DataFrame(rows))
    print(t[(t.width==6)&t.term.isin(['raw','paired_residual'])][
        ['sample','area','term','value','se','test_only','train_only','t','adjusted']].round(6).to_string(index=False))
    print(a[(a.width==6)&(a.area=='north')][
        ['sample','model','raw','predicted','residual','fraction','delta_se','joint_p','adjusted']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
