"""Adverse translations. Fit mock mixtures, including rare anti-aligned shifts, to measured moments.

These are constructive examples. The fitted weights are not cluster population inferences.
"""
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from .fetch import ROOT,DERIVED
from .measure import read_sample,load,annulus
from .inference import weight,phase,group_sum,ratio_se
from .confirm import quantities
from .inject import fit,gaussian_mix
from .photons import centers
from .geometry import vector

BINS=[(0,.2),(.2,.4),(.4,.6),(.6,.8),(.8,1.1),(1.1,1.5)]
SPIN2=[(0,.3),(.3,.8),(.8,1.3)]


def diagnostics(a,c):
    w=weight(a)
    p,q=phase(a,'SLOSH'),phase(a,'ELLIPTICITY')
    bg=annulus(c,1.5,2)[:,0].real
    for j,(lo,hi) in enumerate(BINS):
        v=annulus(c,lo,hi)
        yield f'mono{j}',v[:,0].real-bg,w,1
        yield f'dip{j}',(v[:,1]*p.conj()).real,w,1
    for j,(lo,hi) in enumerate(SPIN2):
        yield f'quad{j}',(annulus(c,lo,hi)[:,2]*q.conj()).real,w,1
    yield 'E1',(annulus(c)[:,1]*p.conj()).real,w,1
    for key,z,w,d in quantities(a,c):
        yield key,z.real,w,2 if key=='scalar' else 3


def summary(a,c):
    cols,y,wt,degree=zip(*diagnostics(a,c))
    y,w=np.array(y).T,np.array(wt).T
    w=w/w.sum(axis=0)
    mu=(w*y).sum(axis=0)
    scores=group_sum(w*(y-mu),a.block.values)
    cov=scores.T@scores*(len(scores)/(len(scores)-1))
    return list(cols),mu,cov,np.array(degree)


def design(a,c):
    amp,_,_=fit(a,c)
    p=phase(a,'SLOSH')
    mags=[0,.01,.02,.035,.05,.07,.1,.15,.2,.25,.3,.4,.5,.6,.7,.8]
    rows=[]
    for outer,grid in [(0,mags),(.04,[0,.01,.02]),(.08,[0,.01,.02]),(.16,[0,.01,.02])]:
        for x in grid:
            sim=gaussian_mix(a,amp,.055,x*p,outer*p)
            cols,mu,_,deg=summary(a,sim)
            odd=np.array([s.startswith('dip') or s in ('E1','scalar','tensor') for s in cols])
            for direction in ([1,-1] if x and outer==0 else [1]):
                for scale in [.65,1.,1.6,2.5,4.]:
                    expect=mu*scale**deg*np.where(odd,direction,1.)
                    rows.append(dict(offset=x*direction,outer=outer,amp=scale,**dict(zip(cols,expect))))
    return pd.DataFrame(rows)


def compare(grid,cols,obs,cov):
    """Find nearest point on each convex hull with a stabilized covariance metric."""
    results=[]
    models=[]
    keep=np.array([k!='E1' for k in cols])
    # Do not count E1 twice when evaluating the multivariate residual.
    se=np.sqrt(np.diag(cov))
    cov=.90*cov+.10*np.diag(np.diag(cov))
    factor=np.linalg.cholesky(cov[np.ix_(keep,keep)])
    rigid=grid.outer==0
    for name,use in [('forward',rigid&(grid.offset>=0)),('common_amp',rigid&(grid.amp==1)),
                     ('rigid_small',rigid&(grid.offset.abs()<=.1)),
                     ('rigid',rigid),('nonconcentric',grid.offset>=0)]:
        g=grid[use].reset_index(drop=True)
        m=g[cols].values
        diff=np.linalg.solve(factor,(m-obs).T[keep])
        # Nonnegative least squares with a sum constraint enforced explicitly.
        from scipy.optimize import nnls
        w,_=nnls(np.vstack((diff,1000*np.ones(len(g)))),np.r_[np.zeros(keep.sum()),1000.])
        w/=w.sum()
        pred=w@m
        err=(pred-obs)/se
        for k,v,z in zip(cols,pred,err):
            results.append(dict(model=name,quantity=k,observed=obs[cols.index(k)],se=se[cols.index(k)],
                                prediction=v,standardized=z,distance2=np.sum((diff@w)**2)))
        for j in np.where(w>1.e-5)[0]:
            models.append(dict(model=name,fraction=w[j],**g.iloc[j][['offset','outer','amp']].to_dict()))
        print(name,'distance²',round(np.sum((diff@w)**2),2),'largest residual',cols[np.argmax(abs(err))],
              round(abs(err).max(),2),'E1,S,T',np.round(pred[-3:],3),flush=True)
    return pd.DataFrame(results),pd.DataFrame(models)


def exact(grid,cols,obs):
    """Minimum fraction with a negative rigid offset matching E1 and S, holding mean amplitude at one."""
    rows=[]
    for maxamp in [1.,1.6,2.5,4.]:
        for bound in [.2,.4,.6,.8]:
            g=grid[(grid.outer==0)&(grid.amp<=maxamp)&(grid.offset.abs()<=bound)]
            matrix=np.array([np.ones(len(g)),g.amp,g.E1,g.scalar])
            fit=linprog((g.offset<0).astype(float),A_eq=matrix,
                        b_eq=[1.,1.,obs[cols.index('E1')],obs[cols.index('scalar')]],bounds=(0,None))
            row=dict(max_amp=maxamp,max_shift=bound,feasible=fit.success)
            if fit.success:
                pred=fit.x@g[cols].values
                row.update(negative=fit.fun,rms_shift=np.sqrt(fit.x@(g.offset.values**2)),
                           tensor=pred[-1],inner_mono=pred[0],inner_dip=pred[1])
            rows.append(row)
    return pd.DataFrame(rows)


def direct(a,c):
    """Empirical alternative-center offsets as if each were the true y center."""
    act=pd.read_csv(DERIVED/'crossmatch.csv')
    p=phase(a,'SLOSH')
    amp,_,_=fit(a,c)
    rows=[]
    for tag in ['detect','bcg','opt','act']:
        if tag=='act':
            ra,d=act.act_ra.values,act.act_dec.values
        else:
            b=centers(a,tag)
            ra,d=b.cra.values,b.cdec.values
        ok=np.isfinite(ra)&np.isfinite(d)&(abs(d)<=90)
        dv=np.zeros(len(a),complex)
        dv[ok]=vector(a.RA_XFIT.values[ok],a.DEC_XFIT.values[ok],ra[ok],d[ok])/a.theta.values[ok]
        good=ok&(abs(dv)<=.5)
        b=a[good]
        dp=(dv[good]*p[good].conj()).real
        w=weight(b)
        shift,se=ratio_se(w*dp,w,b.block.values)
        sim=gaussian_mix(b,amp,.055,dv[good])
        for label,y in [('observed',c[good]),('rigid_mock',sim)]:
            keys,mu,cov,_=summary(b,y)
            rows.append(dict(center=tag,model=label,n=good.sum(),shift=shift,shift_se=se,
                             rms=np.sqrt(np.average(abs(dv[good])**2,weights=w)),tail_neg=np.mean(dp<-.2),
                             **{k:v for k,v in zip(keys,mu) if k in ['E1','scalar','tensor']}))
    return pd.DataFrame(rows)


if __name__=='__main__':
    a=read_sample()
    c=load('y',a)
    cols,obs,cov,deg=summary(a,c)
    grid=design(a,c)
    grid.to_csv(DERIVED/'offset_grid.csv',index=False)
    res,params=compare(grid,cols,obs,cov)
    exact_fits=exact(grid,cols,obs)
    cent=direct(a,c)
    for tag,t in [('offset_fits',res),('offset_params',params),('offset_exact',exact_fits),('offset_empirical',cent)]:
        t.to_csv(ROOT/f'results/{tag}.csv',index=False,float_format='%.10g')
    print(cent.round(4).to_string(index=False))
