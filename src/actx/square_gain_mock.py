"""Z25b. Counterexamples on actual residual exposures, in micro-y."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import square_gain as c
from .compact import write_csv

N=8192
SEED=825103
GAIN=.120
AMPLITUDE=.004
NOISE=2.
CASES=['null','constant','random','adverse','positive','X','both','gradient_X']


def nonnegative(w,u,target=.5):
    """Closest attainable RMS at or below target with a positive-part linear tilt."""
    p=w/w.sum()
    if abs(p@u)>1.e-9 or not np.isclose(p@u**2,1.) or target<=0.:
        raise ValueError('standardization')
    cap=1./p[u==u.max()].sum()-1.
    if cap<=target**2:
        return (u==u.max()).astype(float)/(p[u==u.max()].sum())
    lo,hi=u.min()-2./target,u.max()
    for _ in range(70):
        mid=(lo+hi)*.5
        a=np.maximum(0.,u-mid)
        if p@a<=0.:
            hi=mid
            continue
        a/=p@a
        if p@(a-1.)**2<target**2:
            lo=mid
        else:
            hi=mid
    ans=np.maximum(0.,u-lo)
    ans/=p@ans
    np.testing.assert_allclose(p@(ans-1.)**2,target**2,atol=1.e-10)
    return ans


def inject(g,seed=SEED,n=N):
    rng=np.random.default_rng(seed)
    w,b,h,r=c.context(g)
    u=h/np.sqrt(w@h**2/w.sum())
    z=h-(r@h)/r.sum()
    z/=np.sqrt(r@z**2/r.sum())
    pos=nonnegative(w,u)
    region=len(w)
    crit=student.ppf(.975,region-1)
    scale=np.sqrt(region/(region-1))
    inv=np.linalg.inv(g.sum(axis=0))
    # Cholesky-equivalent draws use the known within P_x|D variance.
    rows=[]
    for case in CASES:
        ix=case in ('X','both','gradient_X')
        gain=np.zeros_like(w) if case in ('null','X','gradient_X') else np.full_like(w,GAIN)
        if case=='adverse':
            gain*=1.+.5*u
        if case=='positive':
            gain*=pos
        target=AMPLITUDE if ix else 0.
        x=np.full_like(w,target)
        if case=='gradient_X':
            x+=.002*z
        np.testing.assert_allclose(r@x/r.sum(),target,atol=1.e-12)
        pool_truth=(inv@(g@np.stack([gain,x],axis=1)[:,:,None]).sum(axis=0))[1,0]
        parts=[]
        for step in range(0,n,512):
            batch=min(n-step,512)
            amp=gain[:,None]
            if case=='random':
                amp=amp*np.exp(.5*rng.normal(size=(region,batch))-.125)
            mD=w[:,None]*(amp+(x*b)[:,None])+NOISE*np.sqrt(w[:,None])*rng.normal(size=(region,batch))
            mR=r[:,None]*x[:,None]+NOISE*np.sqrt(r[:,None])*rng.normal(size=(region,batch))
            s=np.stack([mD,mR+b[:,None]*mD],axis=1)
            pooled=inv@s.sum(axis=0)
            dd=inv@(s-g@pooled)
            area=mR.sum(axis=0)/r.sum()
            da=(mR-r[:,None]*area)/r.sum()
            change=pooled[1]-area
            if step==0:
                y,_=c.pieces(g,s[:,:,:3])
                np.testing.assert_allclose(y['delta'],change[:3],atol=1.e-10)
            parts.append(np.stack([pooled[1],area,change,
                          scale*np.linalg.norm(dd[:,1],axis=0),scale*np.linalg.norm(da,axis=0),
                          scale*np.linalg.norm(dd[:,1]-da,axis=0)]))
        v=np.column_stack(parts)
        for k,model in enumerate(['pool','area','difference']):
            own=[pool_truth,target,pool_truth-target][k]
            relative=target if k<2 else 0.
            y,err=v[k],v[k+3]
            if err.min()<=0. or not np.isfinite(v).all():
                raise ArithmeticError('simulation instability')
            rows.append(dict(case=case,term=model,n=n,expected=own,target=relative,
                mean=y.mean(),sd=y.std(ddof=1),avg_se=err.mean(),minimum_gain=gain.min() if case!='random' else np.nan,
                bias=y.mean()-relative,coverage=np.mean(abs(y-relative)<=crit*err),
                coverage_own=np.mean(abs(y-own)<=crit*err),reject_zero=np.mean(abs(y)>crit*err)))
    return pd.DataFrame(rows)


def run():
    rows=[]
    for j,tag in enumerate(c.m.o.SAMPLES):
        z=c.m.collect(tag)
        rows.append(inject(z['gram'][:,0,1:3,1:3],[SEED,j]).assign(survey=tag))
    tab=pd.concat(rows,ignore_index=True)
    print(tab[tab['case'].isin(['positive','random'])].round(5).to_string(index=False))
    write_csv(c.OUT/'square_gain_mock.csv',tab)


if __name__=='__main__':
    run()
