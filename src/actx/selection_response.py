"""W4c. Compare the analytic selection leakage, protected result and actual classes."""
import numpy as np
import pandas as pd
from .selection_stress import EPS,ORDER,SAMPLES,path,load
from .repeat_forecast import metric,OUT,SCALES
from .edge_profile import vector,covariance


def summarize(tag,random):
    f=load(tag)
    with np.load(path(tag,random)) as d:
        t={k:d[k] for k in d.files}
    k=np.searchsorted(f['block'],t['block'])
    np.testing.assert_equal(f['block'][k],t['block'])
    np.testing.assert_equal(f['n'][k],t['n'])
    np.testing.assert_equal(t['names'],ORDER[:1] if random else ORDER)
    np.testing.assert_equal(t['epsilon'],EPS if random else [])
    _,c,info=metric(f['basis'][k,1,1:],f['V'][k,1,1:,1:],SAMPLES[tag][2])
    w=info/info.sum()
    h=c/info[:,None]
    for j,name in enumerate(t['names']):
        def variance(q):
            return (w*w)@np.einsum('bi,bij,bj->b',h,t[q][:,j,1:,1:],h)
        noise=variance('variance')
        penalty=variance('protected_variance')/noise
        book=dict(sample=tag,random=random,partition=name)
        yield 'support',dict(**book,groups=len(w),galaxies=t['n'].sum(),lost=len(f['block'])-len(k),
                max_classes=t['classes'][:,j].max(),max_rank=t['rank'][:,j].max(),
                untested=w[t['classes'][:,j]<2].sum(),drift=t['drift'][:,j].max(),
                low_ratio=np.nanmin(t['low'][:,j]),null_se=np.sqrt(noise),variance_ratio=penalty)
        for r in range(t['raw'].shape[-1]):
            eps=EPS[r-1] if r else np.nan
            key=dict(**book,epsilon=eps)
            series={label:t[label][:,j,1:,r] for label in ['raw','conditional','clean']}
            if random and r>0:
                series['prediction']=t['predicted'][:,j,1:]*eps**2
                series['residual']=series['raw']-series['prediction']
            series['subtracted']=series['raw']-series['conditional']
            series['change']=series['clean']-series['raw']
            full=dict(**key)
            detail=[]
            for label,values in series.items():
                agg=(h*values).sum(axis=1)
                m=w@agg
                s=w*(agg-m)
                full[label]=m
                full[label+'_se']=np.sqrt(covariance(s))
                v,errs=vector(values,w)
                err=np.sqrt(covariance(errs).diagonal())
                for i,angle in enumerate(SCALES[1:]):
                    yield 'angles',dict(**key,estimator=label,scale=angle,y=v[i],se=err[i])
                for b,x,score in zip(t['block'],agg,s):
                    detail.append(dict(**key,estimator=label,block=b,y=x,score=score))
            yield 'contrast',full
            for d in detail:
                yield 'scores',d


def main():
    out={}
    for tag,random in [('lrg',True),('lrg',False),('elg',False)]:
        for name,row in summarize(tag,random):
            out.setdefault(name,[]).append(row)
    tables={k:pd.DataFrame(v) for k,v in out.items()}
    for label,df in tables.items():
        df.to_csv(OUT/f'classnull_{label}.csv',index=False,float_format='%.12g')
    print(tables['support'].round(6).to_string(index=False))
    print(tables['contrast'].drop(columns=['conditional_se','subtracted','subtracted_se','prediction_se'])
          .round(5).to_string(index=False))


if __name__=='__main__':
    main()

