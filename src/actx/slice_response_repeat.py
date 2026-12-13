"""Z27a. Independent replication of the three >3 MC error cells in 81200e2."""
from fractions import Fraction
import numpy as np
import pandas as pd
from scipy.interpolate import BSpline
from . import slice_response as s
from .compact import write_csv

SEED=702709
DRAWS=2097152


def draw(rng,batch,n,total):
    """Rejection weighted by length of the line section in the last two coordinates."""
    if n<3 or not 0.<total<n or batch<1:
        raise ValueError('sampling domain')
    u=rng.random((batch,n-2))
    t=total-u.sum(axis=1)
    length=1.-abs(t-1.)
    keep=rng.random(batch)<length
    x=np.maximum(0.,t[keep]-1.)+rng.random(keep.sum())*length[keep]
    return np.column_stack([u[keep],x,t[keep]-x])


def quadrature(n,total,lo,hi):
    """Integrate the single-coordinate conditional density with exact residual moments."""
    if not (3<=n<=24 and 0.<total<n and 0.<=lo<hi<=1.):
        raise ValueError('quadrature domain')
    mu,var=map(float,s.sv.rational(n,Fraction(total)))
    normal=BSpline.basis_element(np.arange(n+1))(total)
    small=BSpline.basis_element(np.arange(n),extrapolate=False)
    q,w=np.polynomial.legendre.leggauss(n+3)
    breaks=np.unique(np.clip(total-np.arange(n),lo,hi))
    cuts=np.unique(np.r_[lo,hi,breaks])
    result=np.zeros(2)
    for left,right in zip(cuts[:-1],cuts[1:]):
        for x,weight in zip(left+(q+1.)*(right-left)/2.,w):
            t=float(total-x)
            if not 0.<t<n-1:
                continue
            # Add the between-groups sum of squares for a singleton and its complement.
            out=float(s.sv.rational(n-1,Fraction(t))[0])+(n-1.)/n*(x-t/(n-1))**2
            factor=(right-left)/2.*weight*n*small(t)/normal
            result+=factor*np.array([1.,(out-mu)/np.sqrt(var)])
    return result


def repeat(n,total,lo,hi,seed,trials=DRAWS):
    q=quadrature(n,total,lo,hi)
    expected=s.bins(n,total)[round(lo*10)]
    np.testing.assert_allclose(q,expected,atol=2.e-12)
    mean,var=map(float,s.sv.rational(n,Fraction(total)))
    rng=np.random.default_rng(seed)
    first=np.zeros(2)
    second=np.zeros(2)
    have=0
    while have<trials:
        x=draw(rng,32768,n,total)[:trials-have]
        count=((x>=lo)&(x<hi)).sum(axis=1)
        u=(((x-total/n)**2).sum(axis=1)-mean)/np.sqrt(var)
        z=np.column_stack([count,u*(count-q[0])])
        first+=z.sum(axis=0)
        second+=(z*z).sum(axis=0)
        have+=len(x)
    avg=first/trials
    mc=np.sqrt((second/trials-avg**2)/(trials-1.))
    for j,field in enumerate(['number','response']):
        yield dict(n=n,total=total,lo=lo,hi=hi,field=field,draws=have,
                   analytic=expected[j],integral=q[j],fresh=avg[j],mc=mc[j],t=(avg[j]-q[j])/mc[j])


def run():
    old=pd.read_csv(s.sv.OUT/'slice_response_monte.csv')
    chosen=old[old.t.abs()>3.]
    groups=chosen[['n','total','lo','hi']].drop_duplicates()
    if len(chosen)!=3 or len(groups)!=2:
        raise ValueError('target selection changed')
    rows=[]
    for i,settings in enumerate(groups.itertuples(index=False,name=None)):
        rows.extend(repeat(*settings,[SEED,i]))
    t=pd.DataFrame(rows).merge(old[['n','total','lo','hi','field','t']].rename(columns={'t':'original_t'}),
                         on=['n','total','lo','hi','field'],validate='one_to_one')
    if len(t)!=4:
        raise ValueError('old results changed')
    print(t.round(7).to_string(index=False))
    write_csv(s.sv.OUT/'slice_response_repeat.csv',t)


if __name__=='__main__':
    run()
