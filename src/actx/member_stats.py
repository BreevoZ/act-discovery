"""Z33. Profile transfer, measured pair response, residual and pixel loss."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import member_fit as f
from .inference import holm,group_sum
from .ratios import fieller
from .compact import write_csv

m,a=f.m,f.a
geo=a.checks.a
OUT=a.p.c.OUT
CASES=m.op.CASES
FIELDS=m.FIELDS
PRIMARY=['y4','cib4']
FILES=['audit','design','tests','pixel','profile','terms','change']


def se(v):
    return np.sqrt((v*v).sum(axis=0)*len(v)/(len(v)-1.))


def inventory(z,ref):
    for j,b in enumerate(ref.blocks):
        t=z['checks'][j]
        yield dict(block=b,pixels=z['pixels'][j,0],retained=z['pixels'][j,1],
             area_sr=z['moment'][j,0,0,0],kept_sr=z['moment'][j,1,0,0],
             candidates=z['support'][j],checked=int(t[0]),max_error=t[1],
             peak_count=int(t[2]),max_forward=t[3],peak_value=t[4],
             max_dc=abs(z['dc'][j]).max(),groups=ref.use[j].sum())


def support(key,p,b,d):
    train=p.train.sum(axis=1)
    return dict(model=key,columns=p.gram.shape[1],train_sets=len(b.groups),
             areas=len(train),gap=f.SPECS[key][1],excluded=int(f.SPECS[key][-1]),
             min_train=train.min(),max_train=train.max(),
             min_eigen=d['floor'].min(),max_eigen=d['ceiling'].max(),
             max_condition=d['condition'].max(),center=p.change.max())


def tests(p,d,key,width,offset):
    label=geo.merge_blocks(p.block,width,offset)
    joint=np.stack([d[x] for x in ['truth_score','prediction_score','optical','training']],axis=-1)
    scores=group_sum(joint,label)
    g=len(scores)
    for i,c in enumerate(CASES):
        for j,field in enumerate(FIELDS):
            if width!=6 and field not in PRIMARY:
                continue
            x=d['truth'][i,j]
            y=d['prediction'][i,j]
            t,b,k,l=scores[:,i,j].T
            h=t-b
            err=se(h)
            mm=np.stack([b,t])
            cov=mm@mm.T*g/(g-1)
            stat=(x-y)/err
            pval=2.*student.sf(abs(stat),g-1)
            ratio=y/x
            kind,lo,hi=fieller(y,x,cov,g)
            yield dict(model=key,case=c,field=field,groups=g,width=width,offset=offset,
                 observed=x,observed_se=se(t),pred=y,pred_se=se(b),pred_optical=se(k),
                 pred_training=se(l),value=x-y,se=err,stat=stat,two=pval,
                 fixed_fit_se=se(t-k),max_share=abs(h).max()/err,corr=np.corrcoef(t,b)[0,1],
                 ratio=ratio,ratio_se=se(b-ratio*t)/abs(x),interval=kind,
                 lower=lo if np.isfinite(lo) else np.nan,upper=hi if np.isfinite(hi) else np.nan)


def profiles(sol,p,d):
    """Single pooled solution, plus range of geographically disjoint coefficients."""
    gram=p.gram.sum(axis=0)
    fit=np.linalg.solve(gram,p.xy.sum(axis=0))
    score=np.linalg.solve(gram,p.xy-p.gram@fit)
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=1.e-8)
    error=se(score)
    for j,x in enumerate(f.ZS[:-1]):
        for k,rad in enumerate(f.RADIUS):
            l=j*len(f.RADIUS)+k
            for i,field in enumerate(FIELDS):
                remote=sol.beta[:,l,i]
                yield dict(field=field,z0=x,z1=f.ZS[j+1],r0=f.RADIUS[k-1] if k else 0.,
                          r1=rad,value=fit[l,i],se=error[l,i],
                          remote_min=remote.min(),remote_max=remote.max())


def terms(p,b,d):
    """Cut the baseline prediction into contributions with all coefficients fixed."""
    kernel=p.kernel
    parts=(kernel[:,:,:,None]*b.beta[:,None]).sum(axis=0)
    np.testing.assert_allclose(parts.sum(axis=1),d['prediction'],atol=5.e-11)
    for j,case in enumerate(CASES):
        for k,field in enumerate(FIELDS):
            for q,v in enumerate(parts[j,:,k]):
                z,r=divmod(q,len(f.RADIUS))
                yield dict(case=case,field=field,z0=f.ZS[z],z1=f.ZS[z+1],
                           r0=f.RADIUS[r-1] if r else 0.,r1=f.RADIUS[r],value=v)


def paired(blocks,results):
    def get(key,case):
        j=CASES.index(case)
        r=results[key]
        x=np.stack([r['truth'][j],r['prediction'][j]],axis=-1)
        u=np.stack([r['truth_score'][:,j],r['prediction_score'][:,j]],axis=-1)
        return x,u
    pairs=[(name,'main','base','main') for name in f.SPECS if name!='base']
    pairs.extend([('base',k,'base',i) for k,i in [('mask5','select5'),('high','low'),('strict','main')]])
    pairs.extend([('outside','mask5','base',i) for i in ['mask5','select5']])
    for model,case,ref,control in pairs:
        v,u=get(model,case)
        y,z=get(ref,control)
        value=v-y
        for width,off in geo.GEO:
            h=group_sum(u-z,geo.merge_blocks(blocks,width,off))
            std=se(h)
            for j,field in enumerate(FIELDS):
                if width!=6 and field not in PRIMARY:
                    continue
                yield dict(model=model,case=case,reference=ref,control=control,
                       width=width,offset=off,field=field,groups=len(h),
                       raw=value[j,0],raw_se=std[j,0],prediction=value[j,1],
                       prediction_se=std[j,1],value=value[j,0]-value[j,1],
                       se=se(h[:,j,0]-h[:,j,1]))


def survey(ref,z):
    if list(ref.cases)!=list(CASES):
        raise ValueError('samples')
    results={}
    for row in inventory(z,ref):
        yield 'audit',row
    for key in f.SPECS:
        p=f.problem(ref,z,key)
        b,d=f.diagnose(p)
        results[key]=d
        yield 'design',support(key,p,b,d)
        if key=='base':
            for row in profiles(b,p,d):
                yield 'profile',row
            for row in terms(p,b,d):
                yield 'terms',row
        for width,off in geo.GEO:
            for row in tests(p,d,key,width,off):
                yield 'tests',row
            v=group_sum(d['pixel_score'],geo.merge_blocks(p.block,width,off))
            for j,field in enumerate(FIELDS):
                yield 'pixel',dict(model=key,width=width,offset=off,field=field,groups=len(v),
                   value=d['gain'][j],se=se(v[:,j]),truth=d['power'][j],cross=d['cross'][j],
                   pred=d['pred'][j],corr=d['cross'][j]/np.sqrt(d['power'][j]*d['pred'][j]))
        print(key,d['condition'].max(),d['prediction'][0,1],flush=True)
    for row in paired(ref.blocks,results):
        yield 'change',row


def run():
    ref,z=m.collect()
    rows={name:[] for name in FILES}
    for name,item in survey(ref,z):
        rows[name].append(item)
    tables={key:pd.DataFrame(v) for key,v in rows.items()}
    t=tables['tests']
    sel=t.model.eq('base')&t['case'].eq('main')&t.field.isin(PRIMARY)
    if not (t[sel].groupby(['width','offset']).size().values==2).all():
        raise ValueError('primary family')
    t.loc[sel,'holm']=t[sel].groupby(['width','offset']).two.transform(holm)
    print(t[sel&t.width.eq(6)].to_string(index=False))
    print(t[t.field.eq('y4')&t['case'].eq('main')&t.width.eq(6)][
          ['model','pred','pred_se','value','se','stat','ratio','lower','upper']].to_string(index=False))
    for name,v in tables.items():
        numeric=v.drop(columns=['upper','lower','holm'],errors='ignore').select_dtypes('number')
        if not np.isfinite(numeric.values).all():
            raise ArithmeticError(name)
        write_csv(OUT/f'member_{name}.csv',v)


if __name__=='__main__':
    run()
