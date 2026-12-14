"""Z97b. Exact quadratic inversion of the paired region-deletion intervals."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .compact import ROOT
from . import racs_modes as k


def solve(a,b,c):
    """Closed sets where ax^2+bx+c is nonpositive, preserving disconnected rays."""
    if not np.all(np.isfinite([a,b,c])):
        raise ValueError('nonfinite quadratic')
    real=[(-np.inf,np.inf)]
    if a==0.:
        if b==0.:
            return real if c<=0. else []
        return [(-np.inf,-c/b)] if b>0. else [(-c/b,np.inf)]
    d=b*b-4.*a*c
    if d<0.:
        return [] if a>0. else real
    if d==0.:
        return [(-.5*b/a,-.5*b/a)] if a>0. else real
    r=-.5*(b+np.copysign(np.sqrt(d),b))
    low,high=sorted([r/a,c/r])
    if a>0.:
        return [(low,high)]
    return [(-np.inf,low),(high,np.inf)]


def combine(sets):
    result=[]
    for x,y in sorted(sets):
        if x>y or np.isnan(x) or np.isnan(y):
            raise ValueError('endpoint ordering')
        if result and result[-1][1]>=x:
            result[-1]=(result[-1][0],max(y,result[-1][1]))
        else:
            result.append((x,y))
    return result


def fraction(sets,base,q):
    """Upper bound on the share in P under the stated sign and gain assumptions."""
    if q<=base:
        raise ValueError('levels')
    possible=[hi for lo,hi in sets if hi>=base]
    if not possible:
        return np.nan
    return min(1.,(max(possible)-base)/(q-base))


def invert(o,p,so,sp,sr,h):
    cov=(so**2+sp**2-sr**2)/2.
    if min(so,sp,sr)<0. or abs(cov)>so*sp+1.e-10:
        raise ValueError('invalid covariance')
    return solve(p*p-(h*sp)**2,2.*(h*h*cov-o*p),o*o-(h*so)**2),cov


def read(name):
    return pd.read_csv(ROOT/'results'/('racs_modes_transfer_'+name+'.csv'))


def run():
    table=read('grid')
    drop=read('delete')
    if len(table)!=126 or not (table.slot=='pair').all() or not (table.radius==2.1).all():
        raise ValueError('expected six paired outcomes')
    out=dict(grid=[],sets=[],bounds=[],benchmark=[])
    for (metric,layer),df in table.groupby(['metric','layer']):
        base=dict(metric=metric,layer=layer)
        intervals=[]
        rows=df[df.term=='observed']
        if len(rows)!=7:
            raise ValueError('partitions')
        for (step,phase),r in df.groupby(['step','phase']):
            covariates=dict(**base,step=step,phase=phase)
            g=r.set_index('term')
            o,p,z=[g.loc[name] for name in ['observed','predicted','residual']]
            np.testing.assert_allclose(o.value-p.value,z.value,atol=2.e-10)
            reg=int(o.regions)
            q=drop[(drop.metric==metric)&(drop.layer==layer)&(drop.step==step)&(drop.phase==phase)]
            if len(q)!=reg or not q.region.is_unique:
                raise ValueError('deletions')
            np.testing.assert_allclose(q.value.std(ddof=0)*np.sqrt(reg-1.),z.se,atol=2.e-10)
            h=t.isf(.05/12.,reg-1)
            sets,cov=invert(o.value,p.value,o.se,p.se,z.se,h)
            contains=any(l<=1.<=u for l,u in sets)
            if contains!=(z.low<=0.<=z.high):
                raise ValueError('inversion mismatch')
            for i,(lo,hi) in enumerate(sets):
                out['grid'].append(dict(**covariates,regions=reg,piece=i,cov=cov,
                   corr=cov/(o.se*p.se),o=o.value,p=p.value,
                   ratio=o.value/p.value if p.value else np.nan,low=lo,high=hi))
            intervals.extend(sets)
        union=combine(intervals)
        for j,(lo,hi) in enumerate(union):
            out['sets'].append(dict(**base,ratio=o.value/p.value if p.value else np.nan,
                       piece=j,parts=len(union),low=lo,high=hi,bounded=int(np.isfinite([lo,hi]).all())))
        for floor in [0.,1.]:
            for level in [2.,3.,4.]:
                out['bounds'].append(dict(**base,floor=floor,threshold=level,
                             upper=fraction(union,floor,level)))
    gain=read('gain')
    anchor=gain[(gain.radius==2.1)&(gain.trial==0)].iloc[0]
    for row in gain[gain.radius==2.1].itertuples(index=False):
        out['benchmark'].append(dict(width=row.width,offset=row.offset,angle=row.angle,
               ratio_of_means=row.ratio/anchor.ratio,lower=row.minimum/anchor.maximum,
               upper=row.maximum/anchor.minimum))
    for key,rows in out.items():
        k.write('ratio_'+key,rows)
    print(pd.DataFrame(out['sets']).to_string(index=False))


if __name__=='__main__':
    run()
