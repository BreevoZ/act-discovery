"""Z21b. Background, excess and their paired geographic uncertainty."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_condition_data as data
from .shell_pair_stats import errors,GEO,holm,OUT
from .compact import write_csv

sc=data.sc
PARTS=['actual','background','excess']
SHUFFLE={'broad':slice(1,1+sc.BROAD),'narrow':slice(1+sc.BROAD,None)}


def quantities(a):
    v=dict(zip(sc.FIELDS,a.transpose(2,0,1)))
    r=v['raw']
    x=v['single']
    y=v['pair']
    both=x+y
    local=v['local_single']+v['local_pair']
    diag=v['same']-x
    res=r-both
    np.testing.assert_allclose(res,v['residual'],atol=1.e-9)
    pairs={'raw':(r,0,0),'predicted':(both,1,1),'residual':(res,-1,-1),
           'diag_residual':(diag,-1,0),'pair_residual':(res-diag,0,-1),
           'local_residual':(r-local,0,0),'conditional':(v['distinct'],0,0)}
    return list(pairs),np.stack([q[0] for q in pairs.values()],axis=-1),np.array(
        [q[1:] for q in pairs.values()]),v


def summarize(z,keep,j,scheme):
    keys,q,coefs,v=quantities(z['total'][keep,j])
    sl=SHUFFLE[scheme]
    if 'grad' in z:
        index=1+list(SHUFFLE).index(scheme)
        g=z['grad'][keep,j].sum(axis=0)
        s=(g[0],g[index],g[0]-g[index])
        train=np.einsum('cat,ka->tck',np.stack(s),coefs)
    else:
        train=np.empty((0,3,len(keys)))
    real=q[:,0]
    shuf=q[:,sl]
    avg=shuf.mean(axis=1)
    u=np.stack([real,avg,real-avg],axis=1)
    # Use the observed OE scale for all controls. The conditional statistic
    # has the Z20 balanced-side square denominator, also fixed to the actual sky.
    scale=np.repeat(np.stack([v['oo'][:,0],v['ee'][:,0]],axis=1)[:,:,None],len(keys),axis=2)
    scale[:,:,keys.index('conditional')]=v['scale'][:,0,None]
    source=scale.sum(axis=0)
    den=np.sqrt(source.prod(axis=0))
    meas=u.sum(axis=0)/den
    influence=u/den-.5*meas*(scale/source).sum(axis=1)[:,None,:]
    np.testing.assert_allclose(influence.sum(axis=0),0.,atol=1.e-10)
    mc=(shuf.sum(axis=0)/den).std(axis=0,ddof=1)/np.sqrt(shuf.shape[1])
    error=np.stack([mc*0.,mc,mc])
    # Delete evaluation cells exactly with the abundance map held fixed.
    leave=(u.sum(axis=0)-u)/np.sqrt((source-scale).prod(axis=1))[:,None,:]
    return keys,meas,influence,train/den,error,leave,u/den


def evaluate(area,info,z,j,scheme,tables):
    keep=z['n'][:,j]>0
    if keep.sum()<12:
        return
    test=info['block'][keep]
    train=info['train']
    keys,meas,x,y,mc,leave,contrib=summarize(z,keep,j,scheme)
    nt=z['n'][keep,j].sum()
    sl=SHUFFLE[scheme]
    fixed=z['fixed'][keep,j,sl].sum(axis=0)/nt
    q=z['total'][keep,j].sum(axis=0)
    s={k:q[:,i] for i,k in enumerate(sc.FIELDS)}
    meta=dict(area=area,subset=sc.SPLITS[j],shuffle=scheme)
    tables['support'].append(dict(**meta,n=nt,regions=len(test),training=len(train),draws=len(fixed),
         fixed=fixed.mean(),min_fixed=fixed.min(),max_fixed=fixed.max(),
         relative_odd_power=s['oo'][sl].mean()/s['oo'][0],
         relative_even_power=s['ee'][sl].mean()/s['ee'][0],
         relative_scale=s['scale'][sl].mean()/s['scale'][0]))
    if j==0:
        k=keys.index('residual')
        for t,b in enumerate(test):
            tables['regions'].append(dict(**meta,block=b,n=z['n'][t,j],actual=contrib[t,0,k],
                        background=contrib[t,1,k],excess=contrib[t,2,k],
                        background_influence=x[t,1,k],excess_influence=x[t,2,k],
                        background_leave=leave[t,1,k],excess_leave=leave[t,2,k]))
    for width,offset in (GEO if j==0 else [(6.,0.),(18.,0.)]):
        a,b,df,se,se0,se1=errors(test,train,x,y,width,offset)
        if min(a,df+1)<4:
            continue
        if not np.isfinite(se).all() or (se<=0).any():
            raise ArithmeticError('geographic scale')
        t=meas/se
        p=2*student.sf(abs(t),df)
        for h,part in enumerate(PARTS):
            for k,key in enumerate(keys):
                row=dict(**meta,term=key,part=part,width=width,offset=offset,
                      regions=a,training=b,df=df,value=meas[h,k],se=se[h,k],mc=mc[h,k],
                      evaluation_error=se0[h,k],template_error=se1[h,k],t=t[h,k],p=p[h,k],
                      min_leave=leave[:,h,k].min(),max_leave=leave[:,h,k].max())
                if key=='residual' and h and not j and area=='north' and scheme=='broad':
                    row['adjusted']=holm(p[1:,k])[h-1]
                tables['estimates'].append(row)


def run():
    tables={k:[] for k in ['estimates','support','regions']}
    for area,info,z in data.collect():
        for j in range(z['n'].shape[1]):
            for scheme in SHUFFLE:
                evaluate(area,info,z,j,scheme,tables)
    t=pd.DataFrame(tables['estimates'])
    prior=pd.read_csv(OUT/'shell_forecast_estimates.csv')
    full=(t.subset=='all')&(t.width==6)&(t.shuffle=='broad')
    for area in ['north','act']:
        z=t[full&(t.part=='actual')&(t.area==area)].set_index('term')
        ref=prior[(prior['sample']==data.NAME)&(prior.width==6)&(prior.area==area)].set_index('term')
        for key,old in [('raw','raw'),('residual','paired_residual'),('pair_residual','pair_residual'),
                        ('diag_residual','diag_residual')]:
            for col in ['value','se']:
                np.testing.assert_allclose(z.loc[key,col],ref.loc[old,col],atol=1.e-10)
    for name,rows in tables.items():
        write_csv(OUT/f'shell_condition_{name}.csv',pd.DataFrame(rows))
    print(t[full&t.term.isin(['residual','conditional','local_residual'])][
        ['area','term','part','value','se','mc','min_leave','max_leave','t','p','adjusted']
        ].round(6).to_string(index=False))


if __name__=='__main__':
    run()
