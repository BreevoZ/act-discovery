"""Z20. Factorial, diagonal and imbalance terms in raw odd–even optical products."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_balance_data as sd
from .inference import holm,group_sum
from .compact import write_csv
from .cmass_moments import merge_blocks,GEO
from .velocity_magnitude import sign_test

PREDICT={'red_high':-1,'blue_high':1,'red_low':1,'boss_low':-1}
FORM=['coarse','fine']


def split(z):
    v=dict(zip(sd.OPT,z.T))
    total=v['oe']
    x,y=v['oo'],v['ee']
    aa=v['positive']+v['negative']
    def base(n):
        return n,x,y
    return {'odd_even':base(total),'same_index':base(v['self']),
            'distinct_index':base(total-v['self']),'local':base(v['local']),
            'external':base(v['external']),'removed_local':base(total-v['local']),
            'removed_external':base(total-v['external']),'local_external':base(v['local']-v['external']),
            'conditional':(v['distinct'],aa,aa),'conditional_with_self':(v['positive']-v['negative'],aa,aa),
            'local_rho':(v['local'],v['bb'],y),'external_rho':(v['external'],v['xx'],y),
            'balance_alignment':(v['bx'],v['xx'],v['bb'])}


def influence(n,x,y):
    """Ratio of numerator to geometric denominator. Keep its uncertainty."""
    a,b=x.sum(),y.sum()
    if min(a,b)<=0:
        raise ValueError('empty optical support')
    d=np.sqrt(a*b)
    mu=n.sum()/d
    u=n/d-.5*mu*(x/a+y/b)
    np.testing.assert_allclose(u.sum(),0.,atol=1.e-12)
    return mu,u


def evaluate(name,ref,variant,block,z,nt,tables):
    prediction=PREDICT[name] if ref=='cross' else 1
    meta=dict(sample=name,reference=ref,variant=variant)
    a=dict(zip(sd.OPT,z.sum(axis=0)))
    tables['counts'].append(dict(**meta,n=nt.sum(),regions=len(block),absent=a['absent'],
        fraction_absent=a['absent']/a['strata'],lost=a['absent_weight']/a['radial_weight'],
        mean_count=a['pairs']/nt.sum(),harmonic=a['common']/nt.sum(),eligible=a['eligible']/nt.sum(),
        mean_unilateral=a['one_side']/nt.sum(),noise=a['variance']/nt.sum(),
        power=a['bb']/nt.sum(),raw_power=a['oo']/nt.sum(),mean_abs_change=a['abs_removed']/nt.sum()))
    diag=split(z)
    keys=list(diag)
    mu,sc=zip(*(influence(*diag[key]) for key in keys))
    fields=np.array(mu)
    scores=np.column_stack(sc)
    raw=np.column_stack([diag[key][0] for key in keys])
    if ref=='cross' and variant=='coarse':
        for k,b in enumerate(block):
            row=dict(**meta,block=b,n=nt[k])
            row.update(dict(zip(sd.OPT,z[k])))
            tables['regions'].append(row)
    for width,offset in (GEO if ref=='cross' else [(6.,0.),(18.,0.)]):
        j=merge_blocks(block,width,offset)
        g=group_sum(scores,j)
        u=group_sum(raw,j)
        n=len(g)
        se=np.linalg.norm(g,axis=0)*np.sqrt(n/(n-1))
        stat=fields/se
        trials=65535 if width==6 else 8191
        direction=np.ones(len(keys))
        direction[keys.index('removed_external')]=prediction
        up,two=sign_test(u*direction,trials,541901)
        for i,key in enumerate(keys):
            if width!=6 and key not in ['conditional','removed_external','odd_even','local','external']:
                continue
            tables['values'].append(dict(**meta,term=key,width=width,offset=offset,regions=n,
                value=fields[i],se=se[i],t=stat[i],p=2.*student.sf(abs(stat[i]),n-1),sign=two[i],
                direction=int(direction[i]),predicted=student.sf(direction[i]*stat[i],n-1),sign_pred=up[i]))
    for key in ['same_index','distinct_index','removed_local','removed_external']:
        a=keys.index(key)
        b=keys.index('odd_even')
        value=fields[a]/fields[b]
        delta=(scores[:,a]-value*scores[:,b])/fields[b]
        err=np.linalg.norm(delta)*np.sqrt(len(delta)/(len(delta)-1))
        tables['ratios'].append(dict(**meta,numerator=key,value=value,se=err,den_t=fields[b]/(
            np.linalg.norm(scores[:,b])*np.sqrt(len(delta)/(len(delta)-1)))))


def run():
    tables={k:[] for k in ['regions','counts','values','ratios']}
    for name,z in sd.collect():
        for i,ref in enumerate(sd.d.REFERENCES):
            for k,variant in enumerate(FORM):
                evaluate(name,ref,variant,z['block'],z['opt'][:,i,k],z['nt'][:,0],tables)
    t=pd.DataFrame(tables['values'])
    main=(t.reference=='cross')&(t.variant=='coarse')
    for key,col,sign in [('removed_external','predicted','sign_pred'),('conditional','p','sign')]:
        for _,rows in t[main&(t.term==key)].groupby(['width','offset']):
            if len(rows)!=4:
                raise ValueError('family')
            t.loc[rows.index,'adjusted']=holm(rows[col].values)
            t.loc[rows.index,'sign_adjusted']=holm(rows[sign].values)
    tables['values']=t
    if not np.isfinite(t[['value','se','t']].values).all():
        raise ArithmeticError('optical errors')
    for key,data in tables.items():
        write_csv(sd.d.OUT/f'shell_balance_{key}.csv',pd.DataFrame(data))
    print(t[main&(t.width==6)&t.term.isin(['odd_even','same_index','distinct_index','removed_external',
                                          'local','external','conditional','conditional_with_self'])][
           ['sample','term','value','se','t','adjusted','sign_adjusted']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
