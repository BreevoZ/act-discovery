"""V4b. Exact and Monte Carlo coverage for a geographic error under Gaussian sky nulls."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.stats import t,chi2
from .scale_cov import FOLDER,COHORTS,ORDERS,SCENARIOS
from .matched_analysis import OUT

DRAWS=24576


def root(V):
    """Symmetric square root. The last row constraint makes a singular matrix normal."""
    s,u=np.linalg.eigh(V)
    if s[0]<-1.e-10*s[-1] or s[-1]<=0.:
        raise ValueError('Covariance is indefinite or without support')
    s[s<1.e-14*s[-1]]=0.
    return (u*np.sqrt(s))@u.T


def tail(A,cut):
    """Exact model P(|t|>cut) for covariance A A'. Craig integral, one positive eigenvalue.

    A[0] gives the mean, A[1:] the B scores. P(x^2>sum eta_j z_j^2)
    for independent standard normals uses an angular integral of the Gaussian
    tail. Taking expectation multiplies the Laplace factors inside the integral.
    """
    B=len(A)-1
    q=np.outer(A[0],A[0])-cut**2*B/(B-1)*(A[1:].T@A[1:])
    d=np.linalg.eigvalsh(q)
    if d[-1]<=1.e-13*np.max(abs(d)):
        return 0.
    if d[-2]>d[-1]*1.e-9:
        raise ValueError('Impossible inertia of t inequality')
    eta=-d[d<-1.e-13*np.max(abs(d))]/d[-1]
    def integrand(theta):
        return np.exp(-.5*np.log1p(eta/np.sin(theta)**2).sum())
    return 2./np.pi*quad(integrand,0.,np.pi/2,epsabs=1.e-22,epsrel=1.e-10)[0]


def marginal(A,V,empirical,draws):
    B=len(A)-1
    c=B/(B-1.)
    k=V[1:,1:]
    d=np.trace(k)
    df=d*d/np.sum(k*k)
    sigma=np.sqrt(V[0,0])
    expected=np.sqrt(c*d)
    u=np.sqrt(c*(draws[:,1:]**2).sum(axis=1))
    z=draws[:,0]/u
    obs=empirical[0]/np.sqrt(c*(empirical[1:]@empirical[1:]))
    a=t.ppf(.975,B-1)
    b=t.ppf(.995,B-1)
    return dict(blocks=B,empirical=empirical[0],empirical_t=obs,empirical_se=np.sqrt(c*(empirical[1:]@empirical[1:])),
                exact_sigma=sigma,expected_se_rms=expected,scale_ratio=expected/sigma,
                estimated_df=df,mc_sigma=draws[:,0].std(ddof=1),mc_se_rms=np.sqrt((u@u)/len(u)),
                exact_size_05=tail(A,a),mc_size_05=(abs(z)>a).mean(),
                exact_size_01=tail(A,b),mc_size_01=(abs(z)>b).mean(),
                model_tail=tail(A,abs(obs)),usual_tail=2*t.sf(abs(obs),B-1))


def multivariate(X,Y,rho):
    """Correlated long-scale and white sky components with known null responses."""
    y=rho*X+np.sqrt(1.-rho**2)*Y
    B=X.shape[1]-1
    c=B/(B-1.)
    x1,x2=X[:,0],y[:,0]
    a=c*np.sum(X[:,1:]**2,axis=1)
    b=c*np.sum(y[:,1:]**2,axis=1)
    r=c*np.sum(y[:,1:]*X[:,1:],axis=1)
    q=(b*x1*x1+a*x2*x2-2*r*x1*x2)/(a*b-r*r)
    critical=t.ppf(.95,B-1)
    return dict(correlation=rho,nominal_wald_size=(q>chi2.ppf(.95,2)).mean(),
                joint_directional_size=((x1<-critical*np.sqrt(a))&(x2>critical*np.sqrt(b))).mean(),
                estimated_correlation=np.mean(r/np.sqrt(a*b)))


def evaluate(item):
    name,method,seed=item
    rng=np.random.default_rng(seed)
    exact=[]
    joint=[]
    with np.load(FOLDER/f'cov_{name}_{method}.npz') as f:
        data=f['empirical']
        meta=dict(cohort=name,ordering=method,draws=DRAWS,seed=seed)
        indep=f['independent']
        Y=rng.standard_normal((DRAWS,len(data)))@root(indep).T/np.sqrt(indep[0,0])
        for key in SCENARIOS:
            V=f[key]
            A=root(V)
            X=rng.standard_normal((DRAWS,len(data)))@A.T
            line=marginal(A,V,data,X)
            # A different filter changes the data. Do not evaluate the long-band t against that law.
            if key=='low_band':
                for field in ['empirical','empirical_se','empirical_t','model_tail','usual_tail']:
                    line.pop(field)
            exact.append(dict(**meta,model=key,max_transform_error=f['transform_error'].item(),**line))
            X/=np.sqrt(V[0,0])
            if key in ['plus_red','coherent','modulated']:
                for rho in [-.40,0.,.40,.90]:
                    joint.append(dict(**meta,model=key,**multivariate(X,Y,rho)))
        print(name,method,round(exact[1]['scale_ratio'],4),round(exact[1]['exact_size_05'],5),flush=True)
    return exact,joint


def run():
    tasks=[(name,key,151007+100*j+i) for i,name in enumerate(COHORTS) for j,key in enumerate(ORDERS)]
    with ThreadPoolExecutor(max_workers=4) as pool:
        result=list(pool.map(evaluate,tasks))
    for index,name in enumerate(['marginal','joint']):
        pd.DataFrame([row for batch in result for row in batch[index]]).to_csv(
            OUT/f'scale_{name}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
