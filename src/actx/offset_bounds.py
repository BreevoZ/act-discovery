"""Search a larger library of rigid shifts for examples compatible with the radial data."""
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import linprog
from .offsets import summary
from .inject import gaussian_mix,fit
from .inference import phase
from .measure import read_sample,load
from .fetch import ROOT,DERIVED


def task(spec):
    a,amp,width,ell,angle=spec
    p=phase(a,'SLOSH')
    rows=[]
    for x in [0,.02,.06,.12,.2,.3,.45,.6,.8]:
        sim=gaussian_mix(a,amp,ell,x*p*np.exp(1j*angle),width=width)
        cols,mu,_,degree=summary(a,sim)
        odd=np.array([s.startswith('dip') or s in ('E1','scalar','tensor') for s in cols])
        for sign in ([1,-1] if x else [1]):
            for scale in [.5,1.,1.5,2.,3.,4.]:
                v=mu*scale**degree*np.where(odd,sign,1.)
                rows.append(dict(offset=x*sign,width=width,ell=ell,amp=scale,
                                 angle=angle,**dict(zip(cols,v))))
    return pd.DataFrame(rows)


def optimize(g,cols,obs,cov,nuisance):
    """Minimize largest marginal standardized discrepancy. No probability interpretation."""
    m=g[cols].values
    se=np.sqrt(np.diag(cov))
    n=len(g)
    z=((m-obs)/se).T
    mat=np.vstack([z,-z])
    rhs=np.zeros(len(mat))
    left=np.column_stack([mat,-np.ones(len(mat))])
    # Impose optional bounds on the population of tails and amplitude scatter.
    if nuisance:
        a=np.array([(g.offset.abs()>.2).astype(float),
                    ((g.offset<-.2)&(g.amp>1.5)).astype(float),g.offset**2,
                    ((g.amp*g.width**2-1)**2)])
        left=np.vstack((left,np.column_stack((a,np.zeros(len(a))))))
        rhs=np.r_[rhs,.08,.01,.15**2,.6**2]
    result=linprog(np.r_[np.zeros(n),1.],A_ub=left,b_ub=rhs,A_eq=[np.r_[np.ones(n),0.]],b_eq=[1.],
                   bounds=(0,None))
    assert result.success
    w=result.x[:-1]
    return w,w@m,(w@m-obs)/se


def main():
    a=read_sample()
    c=load('y',a)
    cols,obs,cov,_=summary(a,c)
    amp,_,_=fit(a,c)
    specs=[(a,amp,width,ell,angle) for width in [.6,.8,1.,1.3,1.7] for ell in [0.,.055,.14]
           for angle in [0.,-.9,.9]]
    with ProcessPoolExecutor(max_workers=5) as pool:
        data=[]
        for j,res in enumerate(pool.map(task,specs)):
            data.append(res)
            if (j+1)%5==0:
                print('Grids',j+1,'of',len(specs),flush=True)
    grid=pd.concat(data,ignore_index=True)
    grid.to_csv(DERIVED/'offset_large_grid.csv',index=False)
    rows=[]
    weights=[]
    fits=[]
    for max_amp in [1.5,2.,3.,4.]:
        for offset in [.2,.45,.8]:
            for constraints in [False,True]:
                g=grid[(grid.amp<=max_amp)&(grid.offset.abs()<=offset)].reset_index(drop=True)
                w,pred,err=optimize(g,cols,obs,cov,constraints)
                label=dict(max_amp=max_amp,max_shift=offset,restricted=constraints)
                rows.append(dict(**label,largest_abs_z=abs(err).max(),rms_shift=np.sqrt(w@(g.offset.values**2)),
                                 frac_tail=w@(g.offset.abs().values>.2),frac_negative_tail=w@(g.offset.values<-.2),
                                 E1=pred[-3],scalar=pred[-2],tensor=pred[-1]))
                for i in np.flatnonzero(w>1.e-7):
                    weights.append(dict(**label,fraction=w[i],**g.iloc[i,:5].to_dict()))
                for j,k in enumerate(cols):
                    fits.append(dict(**label,quantity=k,observed=obs[j],prediction=pred[j],z=err[j]))
    for label,data in [('offset_bounds',rows),('offset_mixtures',weights),('offset_predictions',fits)]:
        pd.DataFrame(data).to_csv(ROOT/f'results/{label}.csv',index=False,float_format='%.9g')
    print(pd.DataFrame(rows).round(3).to_string(index=False))


if __name__=='__main__':
    main()
