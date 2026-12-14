"""Z108. Direct spin harmonics and independent-noise checks using the catalog pair estimator."""
import numpy as np
import pandas as pd
import ducc0
from . import racs_axis_window as w
from .compact import ROOT

a=w.a
ELLS=[2,20,60,120,240]
REPS=768
SEED=36102974


def harmonics(ell,ra,dec):
    """A full real E basis scaled to sum to unit local variance, at the observed positions."""
    where=np.ascontiguousarray(np.deg2rad(np.column_stack([90.-dec,ra%360.])))
    alm=np.zeros((2,(ell+1)*(ell+2)//2),complex)
    for m in range(ell+1):
        k=ell+m*(2*ell+1-m)//2
        for mode in ([1.] if m==0 else [1.,1.j]):
            alm[0,k]=mode*np.sqrt(4.*np.pi/((2*ell+1)*(1 if m==0 else 2)))
            q,u=ducc0.sht.synthesis_general(alm=alm,loc=where,spin=2,lmax=ell,
                         epsilon=1.e-11,nthreads=1)
            # DUCC uses the colatitude and increasing RA basis. PA is east of north.
            yield q-1.j*u
            alm[0,k]=0.


def direct(m,y):
    count,values=a.fit(m.w,m.geom,m.h,y,m.code)
    if count!=m.ok.sum():
        raise ArithmeticError('changed support')
    return values[:4]


def check_sign(m,y,center,allowed):
    """Even part of paired addition and subtraction on data. Also hold the template fixed."""
    base=m.scores[:,:4].mean(axis=0)
    delta=.4
    shifted=[]
    fixed=[]
    for sign in [-1.,1.]:
        obs=m.y+delta*sign*y
        shifted.append(direct(m,obs))
        _,v=a.evaluate(m.geom,np.ones(len(m.y),bool),obs,center,allowed)
        fixed.append(v[:4])
    full=(np.mean(shifted,axis=0)-base)/delta**2
    target=(np.mean(fixed,axis=0)-base)/delta**2
    exact=direct(m,y)
    np.testing.assert_allclose(full,exact,atol=1.e-10,rtol=0.)
    np.testing.assert_allclose(target,exact[0],atol=1.e-10,rtol=0.)
    return full,target,exact


def harmonic_check(m):
    response=pd.read_csv(ROOT/'results/racs_tile_window_response.csv').set_index('ell')
    diag=pd.read_csv(ROOT/'results/racs_tile_window_matrices.csv').set_index('kind')
    center,allowed,_=m.h.reference(m.code,m.y,np.ones(len(m.y),bool))
    out=[]
    for ell in ELLS:
        power=np.zeros(len(m.w))
        total=np.zeros(4)
        error=np.zeros(4)
        for j,y in enumerate(harmonics(ell,m.w.ra.values,m.w.dec.values)):
            power+=abs(y)**2
            if j in [0,1,2*ell]:
                v,z,exact=check_sign(m,y,center,allowed)
                error=np.maximum(error,np.maximum(abs(v-exact),abs(z-exact[0])))
            else:
                exact=direct(m,y)
            total+=exact
        if j!=2*ell:
            raise ValueError('mode count')
        np.testing.assert_allclose(power,1.,rtol=0.,atol=1.e-8)
        for key,value,delta in zip(w.KINDS,total,error,strict=True):
            pred=response.at[ell,key]
            bound=diag.at[key,'bound']*(ell/w.MAXIMUM)**2
            if abs(pred-value)>bound+1.e-9:
                raise ArithmeticError(('analytic transfer',ell,key,value,pred,bound))
            out.append(dict(ell=ell,kind=key,basis=j+1,expected=pred,measured=value,
                            fixed=total[0],delta=value-pred,bound=bound,
                            addition_error=max(abs(power-1.)),on_data_error=delta))
        print('harmonics',ell,total,flush=True)
    return out


def noise_check(m):
    records=[]
    rng=np.random.default_rng(SEED)
    matrix=pd.read_csv(ROOT/'results/racs_tile_window_matrices.csv').set_index('kind')
    draws=np.stack([direct(m,np.exp(2.j*np.pi*rng.random(len(m.w)))) for _ in range(REPS)])
    for i,key in enumerate(w.KINDS):
        h=matrix.loc[key]
        x=draws[:,i]
        avg=x.mean()
        sd=x.std(ddof=1)
        z=(avg-h.trace)*np.sqrt(REPS)/h.sd
        if abs(z)>6. or not .78<sd/h.sd<1.22:
            raise ArithmeticError(('null',key,z,sd/h.sd))
        records.append(dict(kind=key,seed=SEED,reps=REPS,value=avg,expected=h.trace,
                sd=sd,predicted_sd=h.sd,mcse=sd/np.sqrt(REPS),z=z,
                low=np.quantile(x,.025),high=np.quantile(x,.975)))
    return records


def run():
    m=w.setup()
    harmonic=harmonic_check(m)
    a.d.write('window_harmonic',harmonic)
    stats=noise_check(m)
    a.d.write('window_noise',stats)
    print(pd.DataFrame(stats).to_string(index=False))


if __name__=='__main__':
    run()
