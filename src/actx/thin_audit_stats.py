"""Z35c. New independent masks after two temperature prediction discrepancies."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import thin_audit as w
from .compact import write_csv
from .inference import holm

a,t,mc=w.a,w.t,w.mc
s=t.m.m.FIELDS
FIELDS=mc.NAMES
TEMPERATURE=['B','T']


def stats(samples,model,term):
    for k,field in enumerate(FIELDS):
        y=samples[:,k]
        n=len(y)
        val=y.mean()
        se=y.std(ddof=1)/np.sqrt(n)
        yield dict(model=model,term=term,field=field,seed=w.SEED,n=n,mean=val,
             mcse=se,stat=val/se,two=2.*student.sf(abs(val/se),n-1),
             lower=val-student.ppf(.975,n-1)*se,upper=val+student.ppf(.975,n-1)*se)


def run():
    ref,out=w.collect()
    _,summary=t.m.collect()
    raw=w.centered(out,summary['proj'][:,1:3]@w.d.FEATURES)
    checked=list(w.verify(ref,raw))
    real=t.prepare(ref,summary)
    combined=mc.combine(real,t.injection(real,mc.inj.templates()))
    old=pd.read_csv(a.s.OUT/'thin_mc_draws.csv')
    rows,draws,correlations=[],[],[]
    for key in mc.MODELS:
        idx=mc.pick(key)
        joint=mc.slim(combined,idx)
        b,_,expect=mc.targets(joint)
        effect=np.einsum('gndi,gif->ndf',raw[...,idx],b)
        shared=effect.sum(axis=1)+expect['independent']
        terms=dict(shared=shared-expect['shared'],
              quadratic=effect[:,1],linear=effect[:,0]-expect['anchor']-expect['neighbor'])
        earlier=old[(old.model==key)&(old.term=='shared')]
        averages=earlier.groupby(['draw','field']).value.mean().unstack()[FIELDS].values
        np.testing.assert_allclose(averages[:w.OLD],shared[:w.OLD],atol=2.e-10)
        for term,dev in terms.items():
            samples=dev[w.OLD:]
            rows.extend(stats(samples,key,term))
            for i,v in enumerate(samples):
                draws.append(dict(model=key,term=term,seed=w.SEED,trial=i,**dict(zip(FIELDS,v))))
        fresh=terms['shared'][w.OLD:]
        previous=averages-expect['shared']
        together=np.vstack([previous,fresh])
        rows.extend(stats(together,key,'pooled'))
        for tag,trial in [('earlier',previous),('fresh',fresh),('all',together)]:
            corr=np.corrcoef(trial.T)
            for j,field in enumerate(s):
                for k in range(j):
                    correlations.append(dict(model=key,sample=tag,n=len(trial),
                         field=field,other=s[k],rho=corr[j,k]))
    table=pd.DataFrame(rows)
    use=(table.model=='base')&(table.term=='shared')&table.field.isin(TEMPERATURE)
    if use.sum()!=2 or (table[use].n!=w.NEW).any():
        raise ArithmeticError('audit size')
    table.loc[use,'holm']=holm(table.loc[use,'two'])
    table.loc[table.term.eq('pooled'),'seed']=0
    print(table[use].to_string(index=False))
    for key,df in [('test',table),('pairs',pd.DataFrame(draws)),
            ('overlap',pd.DataFrame(checked)),('correlation',pd.DataFrame(correlations))]:
        if not np.isfinite(df.drop(columns=['holm'],errors='ignore').select_dtypes('number').values).all():
            raise ArithmeticError('numerical audit')
        write_csv(a.s.OUT/('thin_audit_'+key+'.csv'),df)


if __name__=='__main__':
    run()
