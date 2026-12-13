"""Regional sign, correlated Gaussian nulls and conditional injections for Z18."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import velocity_magnitude_data as v,magnitude_shift_data as ms
from .compact import write_csv
from .inference import group_sum
from .cmass_moments import merge_blocks

SEED=8216489
NSIM=16384
SIGNAL=np.array([.035,.025,.035,.025])
LABELS=['B_1.5','B_2.1','T_1.5','T_2.1']
OUT=v.d.OUT


def baseline():
    _,z=next(v.series('lrg'))
    den=z['gram'][:,2,2]
    w=den/den.sum()
    y=z['total'][:,2,:2,:2].reshape(len(w),4)/den.sum()
    scores=y-w[:,None]*y.sum(axis=0)
    return z['block'],w,scores


def template(score,h):
    """Coherent components have the observed map covariance, summed in quadrature."""
    V=score.T@score
    scale=np.sqrt(np.mean((score/np.sqrt(np.diag(V)))**2,axis=1))
    inflation=np.sum(np.bincount(h,weights=scale)**2)
    np.testing.assert_allclose(np.sum(scale**2),1.)
    return scale,np.linalg.cholesky(V),inflation


def draw(score,h,n,rng,kind,rho):
    if kind=='sign':
        if rho!=0.:
            raise ValueError('sign model')
        x=2.*rng.integers(2,size=(n,len(score)),dtype=np.int8)-1.
    elif kind=='normal' and 0<=rho<=1.:
        x=rng.standard_normal((n,len(score)))
    else:
        raise ValueError('noise model')
    noise=x[:,:,None]*score
    if rho:
        scale,ch,_=template(score,h)
        shared=rng.standard_normal((n,h.max()+1,len(ch)))@ch.T
        noise=np.sqrt(1.-rho)*noise+np.sqrt(rho)*scale[None,:,None]*shared[:,h,:]
    return noise


def errors(y,w,h):
    m=y.sum(axis=1)
    residual=y-m[:,None,:]*w[None,:,None]
    n=h.max()+1
    sums=group_sum(residual.transpose(1,0,2),h)
    return m,np.linalg.norm(residual,axis=1)*np.sqrt(len(w)/(len(w)-1)),np.linalg.norm(sums,axis=0)*np.sqrt(n/(n-1))


def rejection(t,df):
    """Reject one-sided Holm nulls at level .05."""
    order=np.argsort(t,axis=1)[:,::-1]
    levels=student.isf(.05/np.arange(t.shape[1],0,-1),df)
    passed=np.logical_and.accumulate(np.take_along_axis(t,order,axis=1)>=levels,axis=1)
    out=np.empty_like(passed)
    np.put_along_axis(out,order,passed,axis=1)
    return out


def simulate(block,w,score):
    h=np.unique(merge_blocks(block,18.,0.),return_inverse=True)[1].ravel()
    _,ch,factor=template(score,h)
    result=[]
    for kind,rho in [('sign',0.),('normal',0.),('normal',.05),('normal',.15),('normal',.30)]:
        rng=np.random.default_rng(SEED)
        obs=[]
        for _ in range(NSIM//256):
            obs.append(errors(draw(score,h,256,rng,kind,rho),w,h))
        y,small,large=map(np.vstack,zip(*obs))
        truth=np.sqrt(np.diag(ch@ch.T)*(1.+rho*(factor-1.)))
        for width,n,se in [(6,len(w),small),(18,h.max()+1,large)]:
            cover=(abs(y)<=student.isf(.025,n-1)*se).mean(axis=0)
            detection=[rejection((y+x*SIGNAL)/se,n-1) for x in (0.,.5,1.)]
            for j,k in enumerate(LABELS):
                result.append(dict(model=kind,rho=rho,width=width,groups=n,draws=len(y),
                    channel=k,truth=truth[j],measured=y[:,j].std(ddof=1),rms_se=np.sqrt(np.mean(se[:,j]**2)),
                    cover=cover[j],size=detection[0][:,j].mean(),any_false=detection[0].any(axis=1).mean(),
                    partial=detection[1][:,j].mean(),full=detection[2][:,j].mean(),
                    injected=SIGNAL[j],any_power=detection[2].any(axis=1).mean()))
    return pd.DataFrame(result)


def displacements():
    z=ms.collect()
    block=z['block']
    results=[]
    for m,mask in enumerate(ms.MASKS):
        for width,offset in [(12.,0.),(18.,0.),(18.,9.),(24.,0.)]:
            h=merge_blocks(block,width,offset)
            d=z['den'][:,m,:-2]
            for k,label in enumerate(LABELS):
                y=z['total'][:,m,:-2,1,k%2,2*(k//2)]
                s=y-d*(y.sum(axis=0)/d.sum(axis=0))
                # A raw cross product avoids the negative effect of fitted centering
                # under the null of *zero* expected signal on the displaced sky.
                raw=(group_sum(y,h)**2).sum(axis=0)/(y*y).sum(axis=0)
                groups=(group_sum(d,h)>0.).sum(axis=0)
                active=(d>0.).sum(axis=0)
                corr=(groups/(groups-1))/(active/(active-1))
                centered=corr*(group_sum(s,h)**2).sum(axis=0)/(s*s).sum(axis=0)
                for l,key in enumerate(ms.LABELS[:-2]):
                    results.append(dict(mask=mask,width=width,grid=offset,channel=label,offset=key,
                                     ratio_raw=raw[l],ratio_centered=centered[l]))
    return pd.DataFrame(results)


def run():
    b,w,s=baseline()
    sim=simulate(b,w,s)
    sky=displacements()
    print(sim[sim.channel=='B_1.5'].round(4).to_string(index=False))
    print(sky[(sky.width==18)&(sky.grid==0)].groupby(['mask','channel']).ratio_raw.agg(['mean','std']))
    write_csv(OUT/'magnitude_simulation.csv',sim)
    write_csv(OUT/'magnitude_spatial.csv',sky)


if __name__=='__main__':
    run()
