"""Z27b. Measured radial responses, conditional benchmarks and paired errors."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cylinder_bands as b
from .compact import write_csv
from .inference import group_sum,holm

m,c,a=b.m,b.c,b.a
LABELS=['inner','middle','outer','edges','difference','beyond']
PRIMARY=['middle','difference']


def combine(x,border=True):
    """Means per 0.1 of the normalized annular area u."""
    if x.shape[-1]!=(13 if border else 10):
        raise ValueError('profile length')
    z=x[...,1:11] if border else x
    small=z[...,:2].mean(axis=-1)
    middle=z[...,2:8].mean(axis=-1)
    large=z[...,8:].mean(axis=-1)
    ends=.5*(small+large)
    extra=[small,middle,large,ends,middle-ends]
    if border:
        extra.append(x[...,11:].mean(axis=-1))
    return np.concatenate([x,np.stack(extra,axis=-1)],axis=-1)


def benchmark(z):
    for j,(lo,hi) in enumerate(b.COUNTS):
        n=z['size'][:,j]
        active=n>0
        if active.sum()<3:
            continue
        raw=combine(z['raw'][:,j],False)
        values=np.concatenate([raw,raw[:,2:3]-raw[:,3:4]],axis=1)
        beta,u,loo=a.scalar(n[active],values[active].reshape(active.sum(),-1))
        beta=beta.reshape(values.shape[1:])
        error=m.errors(u,z['block'][active]).reshape(beta.shape)
        for k,key in enumerate(b.BANDS[1:11]+LABELS[:-1]):
            yield dict(lo=lo,hi=hi,n=n.sum(),areas=active.sum(),band=key,observed=beta[0,k],
                       predicted=beta[1,k],cross=beta[2,k],cross_se=error[2,k],
                       expected=beta[3,k],expected_se=error[3,k],
                       change=beta[4,k],change_se=error[4,k])


def summary(z,j,k):
    y=combine(z['num'][:,j,k])
    counts=combine(z['count']).sum(axis=0)/z['n'].sum()
    p=z['den'][:,j,k]
    b0,u0,_=a.scalar(z['den'][:,0,k],combine(z['num'][:,0,k]).reshape(len(p),-1))
    beta,u,loo=a.scalar(p,y.reshape(len(p),-1))
    if k==0:
        # At fixed exact n, sum of all ten optical slopes must vanish.
        model=beta.reshape(y.shape[1:])
        np.testing.assert_allclose(model[:2,1:11].sum(axis=1),0.,atol=1.e-11)
        idx=len(b.BANDS)+LABELS.index('middle')
        np.testing.assert_allclose(model[:2,idx+3],2.5*model[:2,idx],atol=1.e-11)
    for width,offset in a.GEO if k==0 else m.GROUPS[:1]:
        code=a.merge_blocks(z['block'],width,offset)
        power=group_sum(p,code)
        g=len(power)
        se=m.errors(u,code)
        delta=m.errors(u-u0,code)
        aggregate=group_sum(u,code)
        for h,label in enumerate(b.TRACERS):
            for l,key in enumerate(b.BANDS+LABELS):
                if width!=6 and key not in PRIMARY+['edges']:
                    continue
                if label=='residual' and key in ('core','bin10','bin11','beyond'):
                    continue
                coef=h*y.shape[2]+l
                x,e=beta[coef],se[coef]
                if np.isfinite(e):
                    one=student.cdf(x/e,g-1)
                    two=2.*student.sf(abs(x/e),g-1)
                    influence=abs(aggregate[:,coef]).max()/e
                else:
                    one=two=influence=np.nan
                yield dict(model=b.CASES[j],term=b.cx.TERMS[k],tracer=label,band=key,
                        width=width,offset=offset,groups=g,n=z['n'].sum(),
                        mean=counts[h,l],power=p.sum(),peak=power.max()/power.sum(),
                        value=x,se=e,one=one,two=two,low=loo[:,coef].min(),high=loo[:,coef].max(),
                        change=x-b0[coef],change_se=delta[coef],max_influence=influence)


def adjust(frame):
    use=frame.term.eq('U')&frame.band.isin(PRIMARY)
    for label,ref in [('matched','one'),('other','two')]:
        select=use&frame.tracer.eq(label)
        groups=frame[select].groupby(['model','width','offset'])
        if (groups.size()!=4).any() or len(groups)!=2*len(a.GEO):
            raise ValueError('band family')
        for _,part in groups:
            if np.isfinite(part[ref]).all():
                frame.loc[part.index,'adjusted']=holm(part[ref].values)
    return frame


def data(place='act'):
    rows=[]
    checks=[]
    for tag in b.cx.TAGS:
        z=b.collect(tag,place)
        for j in range(2):
            for k in range(4):
                rows.extend(dict(survey=tag,**row) for row in summary(z,j,k))
        checks.extend(dict(survey=tag,**row) for row in benchmark(z))
    return adjust(pd.DataFrame(rows)),pd.DataFrame(checks)


def run():
    frame,check=data()
    print(check[(check.lo==3)&(check.hi==np.inf)&check.band.isin(PRIMARY+['edges'])][
           ['survey','band','n','cross','cross_se','expected','change','change_se']
           ].round(6).to_string(index=False))
    print(frame[frame.adjusted.notna()&(frame.width==6)][
       ['survey','model','tracer','band','mean','value','se','one','two','adjusted']
       ].round(8).to_string(index=False))
    write_csv(c.OUT/'cylinder_bands.csv',frame)
    write_csv(c.OUT/'cylinder_benchmark.csv',check)


if __name__=='__main__':
    run()
