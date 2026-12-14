"""Z36. Bias and single-realization precision relative to the unthinned footprint."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import inverse_effect as e
from .inference import holm
from .compact import write_csv

m,mc,t=e.m,e.mc,e.t
OUT=e.a.s.OUT
SEED=613139
RESAMPLES=19999
NAMES=e.NAMES
TABLES=['moments','fits','masks','bias','precision','tests','area']
MARGIN=.01


def summarize(v):
    """One independent unit per mask pair. Keep marginal variability across halves too."""
    pair=v.mean(axis=1)
    n=len(pair)
    se=pair.std(ddof=1)/np.sqrt(n)
    mean=pair.mean()
    rmse=np.sqrt((v*v).mean())
    a=student.ppf(.975,n-1)
    return dict(pairs=n,value=mean,mcse=se,lower=mean-a*se,upper=mean+a*se,
               rmse=rmse,half_std=v.std(ddof=1),minimum=v.min(),maximum=v.max())


def precision(v,u,w):
    """Paired nonparametric resampling over masks, always moving both halves together."""
    n=len(v)
    r=(v**2).mean(axis=1)
    s=(u**2).mean(axis=1)
    delta=r-s
    ratio=np.sqrt(r.mean()/s.mean())
    values=np.sqrt((w@r)/(w@s))
    low,high=np.quantile(values,[.025,.975])
    return dict(pairs=n,plain_mse=s.mean(),mse=r.mean(),mse_change=delta.mean(),
        mse_se=delta.std(ddof=1)/np.sqrt(n),ratio=ratio,lower=low,upper=high,
        seed=SEED,resamples=RESAMPLES)


def primary(row):
    n=row['pairs']
    q=student.ppf(1.-.025/4,n-1)
    center=row['value']
    noise=row['mcse']
    lower,upper=center-q*noise,center+q*noise
    margin=MARGIN*abs(row['truth'])
    stat=center/noise
    return dict(**row,stat=stat,two=2.*student.sf(abs(stat),n-1),
           family_lo=lower,family_hi=upper,margin=margin,
           inside=int(lower>-margin and upper<margin))


def compare(key,truth,values,obs,old):
    """Require agreement with independent Z35 refits before interpreting any correction."""
    table=old[old.model==key]
    def reference(field):
        q=table[table.term==field].pivot(index=['draw','half'],columns='field',values='value')
        return q.sort_index()[NAMES].values.reshape(e.d.D,2,len(NAMES))
    np.testing.assert_allclose(values['plain'],reference('fit_shared'),atol=2.e-10,rtol=2.e-10)
    np.testing.assert_allclose(obs,reference('observed'),atol=2.e-10,rtol=2.e-10)
    n=e.d.D
    weights=np.random.default_rng(SEED).multinomial(n,np.full(n,1./n),size=RESAMPLES)
    for name,arr in values.items():
        for j,field in enumerate(NAMES):
            meta=dict(model=key,adjust=name,field=field)
            target=truth['both'][j]
            forecast=truth[name][j]
            yield 'moments',dict(**meta,truth=target,expected=forecast,difference=forecast-target)
            for i in range(n):
                for k,half in enumerate([-1,1]):
                    yield 'masks',dict(**meta,draw=i,half=half,value=arr[i,k,j],
                         observed=obs[i,k,j],error=arr[i,k,j]-target)
            if not np.isfinite(arr[:,:,j]).all():
                continue
            deviation=arr[:,:,j]-target
            plain=values['plain'][:,:,j]-target
            row=dict(**meta,truth=target,expected=forecast,
                    extra=arr[:,:,j].mean()-forecast,**summarize(deviation))
            yield 'bias',row
            if name!='plain':
                shift=summarize(deviation-plain)
                yield 'precision',dict(**meta,change=shift['value'],change_se=shift['mcse'],
                                     **precision(deviation,plain,weights))
            if name=='both' and field in e.a.s.PRIMARY:
                yield 'tests',primary(row)


def run():
    ref,base,corr=m.collect()
    other,draw=e.d.collect()
    np.testing.assert_array_equal(ref.blocks,other.blocks)
    real=t.prepare(ref,base)
    full=mc.combine(real,t.injection(real,mc.inj.templates()))
    old=pd.read_csv(OUT/'thin_mc_draws.csv')
    center=ref.center[0]@e.d.k.BASIS
    rows={key:[] for key in TABLES}
    for i,block in enumerate(ref.blocks):
        a,b=corr['area_checks'][i]
        x,y,z=corr['checks'][i]
        rows['area'].append(dict(block=block,raw_error=a,contact_error=b,
             proj_error=x,mean_error=y,gram_error=z))
    for key in mc.MODELS:
        truth,values,obs,logs=e.trials(full,draw,corr,center,key)
        rows['fits'].extend(logs)
        for name,rec in compare(key,truth,values,obs,old):
            rows[name].append(rec)
    for key,data in rows.items():
        if not data:
            if key=='tests':
                print('no valid primary comparison')
                continue
            raise ArithmeticError(key)
        frame=pd.DataFrame(data)
        if key=='tests':
            if len(frame)==4:
                frame['holm']=holm(frame.two)
            print(frame.to_string(index=False))
        if key not in ['masks','fits'] and not np.isfinite(frame.select_dtypes('number').values).all():
            raise ArithmeticError('bad comparison')
        write_csv(OUT/f'inverse_{key}.csv',frame)


if __name__=='__main__':
    run()
