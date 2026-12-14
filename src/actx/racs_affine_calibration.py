"""Z116. Separate calibration artifacts and gains at central and displaced labels."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.special import expit,logit
from scipy.stats import t
from . import racs_affine as z

a=z.a
CASES=['fixed','intercept','slope']
LABELS=['center','control','contrast']
TERMS=['gain','response','forecast','step','rate','mean','intercept','slope']


def fit(x,y,case):
    """Binary or fractional y. Unit offset-free slope unless estimated explicitly."""
    if case=='fixed':
        return np.array([0.,1.])
    if case not in CASES or not 0.<y.mean()<1.:
        raise ValueError('calibration support')
    beta=np.array([logit(y.mean())-logit(expit(x).mean()),1.])
    def objective(b):
        eta=b[0]+b[1]*x
        return np.logaddexp(0.,eta).sum()-y@eta+.5*(b[1]-1.)**2
    for _ in range(50):
        p=expit(beta[0]+beta[1]*x)
        w=p*(1.-p)
        grad=np.array([np.sum(p-y),x@(p-y)+beta[1]-1.])
        if case=='intercept':
            grad[1]=0.
        if abs(grad).max()<1.e-8:
            return beta
        if case=='slope':
            m=x@w
            mat=np.array([[w.sum(),m],[m,(x*x)@w+1.]])
            step=np.linalg.solve(mat,grad)
        else:
            step=np.array([grad[0]/w.sum(),0.])
        if abs(step).max()>.8:
            start=objective(beta)
            while objective(beta-step)>start+1.e-10:
                step*=.5
        beta-=step
    raise ArithmeticError('no convergence')


def predict(x,y,r,fold,case):
    betas=np.empty((len(y),2))
    for g in np.unique(fold):
        j=fold==g
        betas[j]=fit(x[~j],y[~j],case)
    shift,slope=betas.T
    eta=shift+slope*x
    p=expit(eta)
    f=1000.*z.BETA*slope*r
    delta=-f/2000.
    step=1000.*(np.logaddexp(0.,eta)-np.logaddexp(0.,eta+delta)+y*delta)
    return np.column_stack([f*(p-y),-f*y,f*p,step,y,p,shift,slope]).mean(axis=0)


def paired(w,case):
    x,p=z.probability(w)
    r=np.clip(w.R.values-.034,-.05,.05)
    fold=a.d.s.s.region(w.ra.values,18)%5
    first=predict(x,w.act.values.astype(float),r,fold,case)
    second=predict(x,w.off.values.astype(float),r,fold,case)
    out=np.stack([first,second,first-second])
    np.testing.assert_allclose(out[:,0],out[:,1]+out[:,2],atol=1.e-10)
    if case=='fixed':
        want=z.BETA*1000.*np.mean(r*(w.off.values-w.act.values))
        np.testing.assert_allclose(out[2,0],want,atol=1.e-10)
    return out


def analyze(w,area,case):
    v=w[w.found&w[area]].reset_index(drop=True)
    point=paired(v,case)
    stats=[]
    grids=[]
    memo={}
    for width,phase in a.d.s.GRID:
        reg=a.d.s.s.region(v.ra.values,width,phase)
        ids=np.unique(reg)
        trials=[]
        for i in ids:
            keep=reg!=i
            key=np.packbits(keep).tobytes()
            if key not in memo:
                memo[key]=paired(v[keep],case)
            trials.append(memo[key])
        parts=np.stack(trials)
        df=len(ids)-1
        se=np.sqrt(df)*parts.std(axis=0)
        span=se*t.isf(.0125,df)
        stats.append([se,point-span,point+span,parts.min(axis=0),parts.max(axis=0)])
        for j,name in enumerate(LABELS):
            grids.append(dict(area=area,case=case,target=name,width=width,phase=phase,
                      regions=len(ids),value=point[j,0],se=se[j,0],
                      low=point[j,0]-span[j,0],high=point[j,0]+span[j,0]))
    vals=np.array(stats)
    rows=[]
    for j,name in enumerate(LABELS):
        for k,term in enumerate(TERMS):
            t0=vals[:,:,j,k]
            rows.append(dict(area=area,case=case,target=name,term=term,value=point[j,k],
                se=t0[:,0].max(),low=t0[:,1].min(),high=t0[:,2].max(),
                min_delete=t0[:,3].min(),max_delete=t0[:,4].max()))
    return rows,grids


def run():
    w,*_=a.collect()
    tasks=[(area,case) for case in CASES for area in z.PRIMARY]
    with ThreadPoolExecutor(max_workers=2) as pool:
        runs=list(pool.map(lambda arg:analyze(w,*arg),tasks))
    main=[r for t,_ in runs for r in t]
    tab=a.pd.DataFrame(main)
    old=a.pd.read_csv(a.ROOT/'results/racs_affine_main.csv')
    for area in z.PRIMARY:
        for name,case in [('center','main'),('control','displaced')]:
            v=old[(old.area==area)&(old.case==case)&(old.term=='matched')]
            u=tab[(tab.area==area)&(tab.case=='fixed')&(tab.target==name)&(tab.term=='gain')]
            for k in ['value','low','high']:
                np.testing.assert_allclose(u[k].item(),v[k].item(),atol=1.e-8)
    a.write('calibration',main)
    a.write('calibration_grid',[r for _,g in runs for r in g])
    print(tab[tab.term=='gain'].round(5).to_string(index=False))


if __name__=='__main__':
    run()
