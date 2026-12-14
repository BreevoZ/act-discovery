"""Z100. Estimate the low2 resolution envelope using separate radio data and withheld fields."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from . import racs_epochs_radio as b
from .compact import ROOT,write_csv

SUMMARY=ROOT/'results/racs_boundary_model.csv'
SN=[0.,20.,40.,80.,150.,300.,1000.,np.inf]


def write(tag,records):
    write_csv(ROOT/'results'/('racs_boundary_'+tag+'.csv'),pd.DataFrame(records))


def envelope(snr,p):
    return p[0]+p[1]*(snr/100.)**(-p[2])


def loss(p,ls,ratio,sign,width):
    e=np.exp(-p[2]*ls)
    delta=p[0]+p[1]*e-ratio
    z=sign*delta/width
    bad=expit(z)
    score=sign*bad
    scale=width/len(ls)
    gradient=np.array([score.sum(),score@e,-p[1]*(score@(e*ls))])/len(ls)
    return np.logaddexp(0.,z).sum()*scale,gradient


def solve(snr,ratio,flag):
    if (not np.isin(flag,[0,1]).all() or np.any(snr<=0.) or np.any(ratio<=0.)
            or not np.isfinite(snr+ratio).all() or not 0.<np.mean(flag)<1.):
        raise ValueError('training values')
    ls=np.log(snr/100.)
    sign=2.*flag-1.
    start=[1.06,.04,1.]
    track=[]
    for width in [.01,.002,.0004,.00008]:
        opt=minimize(loss,start,args=(ls,ratio,sign,width),method='L-BFGS-B',jac=True,
                     bounds=[(.94,1.3),(.00001,.5),(.05,3.)],
                     options=dict(maxiter=250,ftol=1.e-15,gtol=1.e-11,maxls=50))
        if not opt.success or not np.isfinite(opt.x).all():
            raise ArithmeticError(str(opt.message))
        start=opt.x
        track.append(dict(width=width,base=start[0],height=start[1],power=start[2],
                     iterations=opt.nit,grad=max(abs(opt.jac)),loss=opt.fun))
    return start,track


def measure(z,p):
    ratio=z.total_flux.values/z.peak_flux.values
    snr=z.peak_flux.values/z.noise.values
    return snr,ratio,np.log(ratio/envelope(snr,p))


def check(out,z,p,label):
    snr,ratio,m=measure(z,p)
    if not np.isfinite(m).all():
        raise ArithmeticError('margin')
    true=z.flag.values
    predicted=m>=0.
    for code in ['both','S','M']:
        subset=np.ones(len(m),bool) if code=='both' else z.s_code.values==code
        for j in [-1,*range(len(SN)-1)]:
            mask=subset if j==-1 else subset&(snr>=SN[j])&(snr<SN[j+1])
            if not mask.any():
                continue
            f=true[mask]
            disagree=predicted[mask]!=f
            gap=m[mask]
            nerr=disagree.sum()
            out.append(dict(sample=label,code=code,interval=j,n=len(f),fields=z.field_id[mask].nunique(),
                 resolved=f.sum(),wrong=nerr,false_resolved=(disagree&(f==0)).sum(),fraction=disagree.mean(),
                 max_error=max(abs(gap[disagree]),default=0.),near=(abs(gap)<.001).sum(),
                 snr=np.median(snr[mask]),ratio=np.median(ratio[mask]),margin=np.median(gap)))
    return (predicted!=true).mean()


def model():
    x=pd.read_csv(SUMMARY,float_precision='round_trip').iloc[-1]
    return np.array([x.base,x.height,x.power]),bool(x.accepted)


def run():
    from . import racs_resolved_data as d
    w,_,_,_=d.collect()
    v=b.matched()
    z=b.r2.collect()
    if not (z.flag.isin([0,1,2]).all() and (z.noise>0.).all() and (z.peak_flux>0.).all()):
        raise ValueError('radio sample')
    pool=z.id.isin(v['p_id'][b.pool(v)]).values
    hold=pd.factorize(z.field_id,sort=True)[0]%5==0
    mask=(~pool)&(z.flag.values<=1)
    train=z[mask&~hold]
    test=z[mask&hold]
    if set(train.field_id)&set(test.field_id) or set(w.r2)&set(z.id[mask]):
        raise ValueError('leakage')
    target=z.set_index('id').loc[w.r2].reset_index()
    np.testing.assert_array_equal(target.flag,w.resolved)
    snr,ratio,_=measure(train,[1.,0.,1.])
    p,path=solve(snr,ratio,train.flag.values)
    checks=[]
    check(checks,train,p,'train')
    error=check(checks,test,p,'test')
    check(checks,z[pool&(z.flag.values<=1)],p,'pool')
    actual=check(checks,target,p,'Z98')
    sn,r,m=measure(target,p)
    np.testing.assert_allclose(sn,w.snr,atol=1.e-10)
    np.testing.assert_allclose(r,w.p_wide,atol=1.e-10)
    for j,q in enumerate(path):
        q.update(source_rows=len(z),excluded=pool.sum(),spurious=(z.flag==2).sum(),
                 train=len(train),test=len(test),target=len(w),accepted=int(j==len(path)-1 and actual<=.01))
    write('model',path)
    write('validation',checks)
    print(path[-1],error,actual,flush=True)
    print(pd.DataFrame(checks).query("interval==-1 and code=='both'").to_string(index=False))


if __name__=='__main__':
    run()
