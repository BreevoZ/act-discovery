"""Z114. Revisit the one noise realization reaching the initial iteration limit."""
import numpy as np
from scipy.optimize import least_squares
from . import racs_gaussian_refit as r

a=r.a


def run():
    prior=a.pd.read_csv(a.ROOT/'results/racs_gaussian_refits.csv')
    fail=prior[(prior.skipped+prior.invalid)>0]
    if len(fail)!=1 or fail.case.item()!='large' or fail.snr.item()!=25 or fail.skipped.item()!=1:
        raise ValueError('initial status changed')
    rng=np.random.default_rng(fail.seed.item())
    xy,h,spectrum,lines,mix,exact,_=r.setup('large')
    base=r.model(xy,r.params(1))[0]
    skipped=[]
    estimates=[]
    for block in range(64):
        images=base+r.noise(rng,43,64,spectrum,lines,mix)/25.
        p,v,ok=r.solve(xy,images)
        for i in np.flatnonzero(ok<=0):
            full,obs,status=r.solve(xy,images[i:i+1],steps=200)
            alt=least_squares(lambda q:(r.model(xy,q[None])[0]-images[i]).ravel(),r.params(1)[0],
                            method='trf',gtol=1.e-13,ftol=1.e-14,xtol=1.e-14)
            if status[0]<=0 or not alt.success:
                raise ValueError('unresolved')
            np.testing.assert_allclose(full[0],alt.x,atol=2.e-7)
            rms=25.*np.sqrt(np.mean((r.model(xy,full)[0]-images[i])**2))
            skipped.append(dict(index=block*64+i,iterations=status[0],
                 change=abs(full[0]-p[i]).max(),solver_difference=abs(full[0]-alt.x).max(),
                 log_peak=obs[0,0],log_total=obs[0,1],residual=rms))
            v[i]=obs[0]
        estimates.append(v)
    if len(skipped)!=1:
        raise ArithmeticError('missing output')
    x=25.*np.concatenate(estimates)
    first=r.assess(np.delete(x,skipped[0]['index'],axis=0),exact)
    np.testing.assert_allclose(first['weight'],fail.weight.item(),atol=1.e-10)
    final=r.assess(x,exact)
    row=dict(**skipped[0],n=len(x),initial=first['weight'],**final)
    a.write('retry',[row])
    print('retry',skipped,'all',first['weight'],final['weight'])


if __name__=='__main__':
    run()
