"""Z11b. Does a frozen calibration predict pressure on separated sky?"""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import coherence_desi as d,coherence_stats as s
from .compact import write_csv
from .inference import holm

cm,c,d0,OUT=d.cm,d.c,d.cd,d.OUT
Y='y4_10'


def combine(first,second,func):
    """Joint influence and actual geographic deletion, including shared cells."""
    blocks=np.union1d(first.block,second.block)
    def align(e):
        a=np.broadcast_to(e.value,(len(blocks),len(e.value))).copy()
        i=np.searchsorted(blocks,e.block)
        h=np.zeros_like(a)
        h[i]=e.score
        a[i]=e.deleted
        return e.value,e.value+1j*1.e-20*h,a
    u,h,a=align(first)
    v,k,b=align(second)
    target=func(u,v)
    names=list(target)
    value=np.array(list(target.values()))
    def pack(items):
        return np.column_stack([items[n] for n in names])
    score=pack(func(h,k)).imag/1.e-20
    deleted=pack(func(a,b))
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=1.e-9)
    if not np.isfinite(deleted).all():
        raise ValueError('invalid comparison')
    return cm.Estimate(blocks,np.isin(blocks,first.block),np.isin(blocks,second.block),
                       names,value,score,deleted)


def forecast(train,test):
    b0=train[...,0]
    bt,rms=test[...,0],test[...,1]
    return dict(test_minus_train=bt-b0,excess=bt-.5*b0,gain=b0*(2.*bt-b0)*rms**2)


def fixed(train,test):
    v=train.value[0]
    def calc(x):
        return v*(2.*x[...,0]-v)*x[...,1]**2
    value=np.array([calc(test.value)])
    score=calc(test.value+1j*1.e-20*test.score).imag[:,None]/1.e-20
    return cm.Estimate(test.block,test.trained,test.tested,['fixed_gain'],
                       value,score,calc(test.deleted)[:,None])


def queries(place):
    for name in d0.fields(place):
        yield name,{}
    for src in ['cib4','triple']:
        yield 'y4_minus_'+src+'_10',dict(transform={Y:1.,src+'_10':-1.})
    for k in list(c.LEVELS)[:-1]:
        yield Y,dict(level=k)
    for k in c.SCORE[1:]:
        yield Y,dict(score=k)
    for k in ['small','tight']:
        yield Y,dict(cut=k)


def family(sky,place,label,kwargs):
    main=sky=='far' and place=='gas' and not kwargs
    if main and label==Y:
        return 'prediction'
    if main and label=='tsznull_10':
        return 'null'
    return 'diagnostic'


def test(table,pick,positive=True):
    a=table[pick]
    if len(a)!=2 or a['sample'].nunique()!=2:
        raise ValueError('family')
    p=student.sf(a.t,a.df) if positive else a.p.values
    if not np.isfinite(p).all():
        raise ValueError('tail')
    table.loc[pick,'p_family']=p
    table.loc[pick,'adjusted']=holm(p)


def diff(first,second):
    return combine(first,second,lambda a,b:dict(difference=a[...,0]-b[...,0]))


def report(items,discovery):
    slopes={}
    fit=s.estimate(s.select(discovery['gas'],'gas',Y))
    rows,geo,comparisons,cells=[],[],[],[]
    for (tracer,sky,mask),t in items.items():
        for label,opts in queries(mask):
            kind=family(sky,mask,label,opts)
            v,e,keys=s.measures(t,mask,label,kind,**opts)
            keys.update(sample=tracer,sky=sky)
            base=(label==Y and not opts)
            if base or kind=='null':
                keys['sign_p_two']=s.sign_check(v)
                geo.extend(cm.describe(e.subset(['slope']),keys,True))
                for i,b in enumerate(v.block):
                    cells.append(dict(sample=tracer,sky=sky,mask=mask,field=label,
                                   block=b,n=int(v.n[i]),influence=e.score[i,0],
                                   deleted=e.deleted[i,0]))
            rows.extend(cm.describe(e,keys))
            if base:
                slopes[tracer,sky,mask]=e
                if sky=='far':
                    test_keys=dict(sample=tracer,sky=sky,mask=mask,contrast='training')
                    comparisons.extend(cm.describe(combine(fit,e,forecast),test_keys,True))
                    comparisons.extend(cm.describe(fixed(fit,e),test_keys,True))
    for sky in d.SKIES:
        for mask in d.MASK:
            e=diff(slopes['high',sky,mask],slopes['low',sky,mask])
            comparisons.extend(cm.describe(e,dict(sample='paired',sky=sky,mask=mask,
                                              contrast='high_minus_low'),True))
        for sample in d.SAMPLES:
            e=diff(slopes[sample,sky,'clear'],slopes[sample,sky,'gas'])
            comparisons.extend(cm.describe(e,dict(sample=sample,sky=sky,mask='paired',
                                              contrast='strict_minus_base'),True))
    for mask in d.MASK:
        for sample in d.SAMPLES:
            e=diff(slopes[sample,'far',mask],slopes[sample,'rest',mask])
            comparisons.extend(cm.describe(e,dict(sample=sample,sky='paired',mask=mask,
                                              contrast='separate_minus_rest'),True))
    table=pd.DataFrame(rows)
    t=pd.DataFrame(comparisons)
    test(table,(table.quantity=='slope')&(table.family=='prediction'))
    test(table,(table.quantity=='slope')&(table.family=='null'),False)
    test(t,(t.quantity=='excess')&(t['mask']=='gas')&(t.width==6))
    for k,v in [('values',table),('transfer',t),('regions',cells),('geography',geo)]:
        write_csv(OUT/f'companion_{k}.csv',pd.DataFrame(v))
    print(table.loc[table.adjusted.notna(),['sample','field','value','se','t','p_family',
                    'adjusted','sign_p_two','jack_se']].to_string(index=False))
    print(t.loc[(t.width==6)&(t['mask']=='gas')&(t.contrast=='training'),
                  ['sample','quantity','value','se','t','p_family','adjusted']].to_string(index=False))


if __name__=='__main__':
    discovery=d0.run()
    items=d.load()
    d.audit(items)
    report(items,discovery)
