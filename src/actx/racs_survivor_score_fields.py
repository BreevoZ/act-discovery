"""Z94. Stress tests for the ranking comparison under different radio fields and calibration."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_survivor_score as s

inc=s.inc


def folds(a,case):
    ra=inc.partition(a.ra.values,'main')
    if case=='original' or case=='raw':
        return ra
    if case not in ['tile','p_field']:
        raise ValueError('fold')
    return np.unique(a[case].values,return_inverse=True)[1]%5


def contrast(a,use,y,key,fold,x,keep):
    """Independently refit just the full model, evaluating one fixed cutoff."""
    ok=keep&use
    scores=np.full(len(keep),np.nan)
    for f in np.unique(fold[ok]):
        train=keep&(fold!=f)
        test=ok&(fold==f)
        if not train.any():
            raise ValueError('training set empty')
        beta=inc.fit.fit(x[train],a.y.values[train])
        scores[test]=x[test]@beta
    drop=s.select(np.stack([scores[ok],a.F.values[ok]]),fold[ok],a.r1.values[ok],[10])[0]
    outcome=y[keep[use],1]
    return np.array([outcome[~d].mean() for d in drop])


def evaluate(key,a,use,y,rows):
    for case in ['original','raw','tile','p_field']:
        fold=folds(a,case)
        x=inc.b.design(a,key,'raw' if case=='raw' else 'main')[0]
        keep=np.ones(len(a),bool)
        test=contrast(a,use,y,key,fold,x,keep)
        direct=s.evaluate(a,use,y,key,fold,x,keep,[10])
        val=test[0]-test[1]
        np.testing.assert_allclose(val,direct[10,'full','F'][1],atol=1.e-12)
        for name,groups in [('tile',a.tile.values),('p_field',a.p_field.values),
                  ('RA6',s.b.s.s.region(a.ra.values,6))]:
            ids=np.unique(groups)
            z=np.stack([contrast(a,use,y,key,fold,x,groups!=g) for g in ids])
            d=z[:,0]-z[:,1]
            sd=d.std()*np.sqrt(len(ids)-1.)
            h=t.isf(.0125,len(ids)-1)*sd
            rows.append(dict(area=key,case=case,delete=name,n=use.sum(),regions=len(ids),
                    full=test[0],simple=test[1],value=val,se=sd,low=val-h,high=val+h,
                    minimum=d.min(),maximum=d.max()))
        print(key,case,val,flush=True)


def run():
    w,z=s.data()
    rows=[]
    for key in ['south','north']:
        evaluate(key,*s.extract(w,z,key,'main'),rows)
    s.b.d.write('score_fields',rows)
    print(pd.DataFrame(rows).groupby(['area','case']).agg({'value':'mean','low':'min','high':'max'}))


if __name__=='__main__':
    run()
