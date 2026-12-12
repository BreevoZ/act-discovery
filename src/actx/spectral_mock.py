"""Finite-sample checks of U2. Gaussian cells with measured cross-map noise scales."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import chi2
from .spectral_analysis import high_sample,regress,moment,OUT
from .spectral_bound import prepare,bound


def mock_inputs():
    a,f,_,_=high_sample()
    y=f[['cib4_long','baseline_long','y4_long','polonly_long','triple_long']]
    fit=regress(a,y)
    M,S=moment(fit,y,y.columns)
    # For a toy population, use observed correlated scatter but specify the true gradients.
    B=len(S)
    L=np.linalg.cholesky(np.cov(S.reshape(B,-1).T))
    return B,L


def model(variant):
    g=np.array([.15,.09])
    h=.10*g
    delta=np.array([.14,-.12])
    other=np.array([-.009,.011])
    v=np.stack([g,h,g,h,g])
    if variant=='within':
        v[0]-=.9*delta
        v[2]=v[0]+delta
    if variant=='two':
        v[0]+=.85*delta
        v[1]+=.65*other
        v[2]=v[0]+delta
        v[3]=v[1]+other
    if variant=='shared':
        v[[0,2,4]]+=delta
    if variant=='weak':
        v[:]=0.
    if variant=='alternative':
        v[1]=v[3]=[-.008,.014]
    return v


def transform(x,template):
    rows=[x[...,:2,:]]
    for j,ref in template:
        t=np.zeros_like(rows[0])
        t[...,ref,:]=x[...,j,:]-x[...,ref,:]
        rows.append(t)
    return np.stack(rows,axis=-3)


def simulate(args):
    key,template,n,seed,B,L=args
    mean=model(key)
    true=transform(mean,template)
    g=np.random.default_rng(seed)
    crit=chi2.isf(.05,2)
    trials=[]
    for j in range(n):
        x=(g.normal(size=(B,len(L)))@L.T).reshape(B,5,2)
        y=transform(x,template)
        A=true+y.sum(axis=0)
        s=y-y.mean(axis=0)
        u=prepare(A,s)
        r=[]
        for radius in [0.,1.]:
            p=bound(*u,[radius]*len(template),critical=crit,tol=.00001,budget=20000)
            r.extend([p['lower']>crit,p['upper']>crit])
        trials.append(r)
    stats=np.mean(trials,axis=0)
    return dict(scenario=key,templates='+'.join(['y4' if j==2 else ('triple' if j==4 else 'polonly')
                                                for j,_ in template]),n=n,seed=seed,
                raw=stats[0],raw_upper=stats[1],bounded=stats[2],bounded_upper=stats[3],
                bounded_mcse=np.sqrt(stats[2]*(1.-stats[2])/n))


def main():
    b,L=mock_inputs()
    tasks=[]
    for label in ['clean','within','two','shared','weak','alternative']:
        for alt in [[(2,0)],[(2,0),(3,1)],[(4,0)]]:
            if label=='two' and len(alt)==1:
                continue
            if label=='within' and alt[0][0]==4:
                continue
            tasks.append((label,alt,2000,11570+len(tasks),b,L))
    with ProcessPoolExecutor(5) as pool:
        out=pd.DataFrame(pool.map(simulate,tasks))
    print(out.round(5).to_string(index=False))
    out.to_csv(OUT/'spectral_mock.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

