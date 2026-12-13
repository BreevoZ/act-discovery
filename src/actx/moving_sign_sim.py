"""Z28c. Stress tests using the real center shares and artificial score laws."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import radius_sign as rs,moving_stats as s
from .compact import write_csv
from .inference import group_sum

MODELS=['null','single','skew','paired','two','mixed']
ROUNDS=2048
DRAWS=1024
ALPHA=.05
CORR=.6
RARE=.03


def drifts(weights,model):
    """Coordinates D11, D22 and (D12+D21)/2. Local means need not have equal rank."""
    z=np.zeros((len(weights),3))
    if model in ['single','skew','paired']:
        z[:,0]=20.*weights
    elif model=='two':
        z[:,:2]=4.*weights[:,None]
    elif model=='mixed':
        for j in [0,1]:
            w=weights[j::2]
            z[j::2,j]=4.*w/w.sum()
    elif model!='null':
        raise ValueError('law')
    return z


def generate(rng,y,n,model,rare=RARE,rho=CORR):
    error=rng.normal(size=y.shape)
    error[:,2]/=np.sqrt(2.)
    if model=='skew':
        error[:,1]=(rare-(rng.random(len(y))<rare))/np.sqrt(rare*(1.-rare))
    elif model=='paired':
        pair=rng.normal(size=(len(y)+1)//2)
        error[:,1]=np.sqrt(1.-rho)*error[:,1]+np.sqrt(rho)*np.repeat(pair,2)[:len(y)]
    d=error*np.sqrt(n[:,None])+y
    return np.column_stack([.5*(d[:,0]+d[:,1]),.5*(d[:,0]-d[:,1]),d[:,2]])


def all_t(c,w,threshold):
    """T rejection of the union null. Test the second direction first."""
    n=len(w)
    a=c[:,0]-c[:,1]
    den=np.linalg.norm(a-w*a.sum())*np.sqrt(n/(n-1.))
    one=den>0. and a.sum()>threshold*den
    if not one:
        return False,False
    h=np.column_stack([c[:,0]+c[:,1],2.*c[:,2],a])
    mu=h.sum(axis=0)
    dx=h-w[:,None]*mu
    var=dx.T@dx*(n/(n-1.))
    for k in [1,-1]:
        z=rs.al.candidate(mu[::k],var[::k,::k])
        if z is None or z[0]<=threshold:
            return True,False
    return True,True


def one_model(weights,model,seed,rounds=ROUNDS,draws=DRAWS):
    rng=np.random.default_rng(seed)
    mean=drifts(weights,model)
    g=len(weights)
    q=student.ppf(1.-ALPHA,g-1)
    counts=np.zeros(5,int)
    for _ in range(rounds):
        c=generate(rng,mean,weights,model)
        # Independent Monte Carlo designs even for small simulated surveys.
        neg=rng.integers(0,2,size=(draws,g),dtype=np.int8).astype(float)
        neg[0]=0.
        delta=-(neg@c)
        tol=rs.tolerance(c)
        single=np.sum(delta[:,0]-delta[:,1]>=-tol)/draws
        trace=np.sum(delta[:,0]>=-tol)/draws
        # This screen is a necessary condition for rejection in all directions.
        union=False
        if single<=ALPHA:
            peak,_=rs.sweep(delta,tol)
            union=peak/draws<=ALPHA
        fixed_t,union_t=all_t(c,weights,q)
        counts+=[single<=ALPHA,union,trace<=ALPHA,fixed_t,union_t]
    return counts


def run():
    rows=[]
    for j,tag in enumerate(s.r.cx.TAGS):
        z=s.s.collect(tag,read_only=True)
        n,block,_,_=s.model_data(z,0)
        for width in [6,18,36]:
            group=s.a.merge_blocks(block,width,0.)
            w=group_sum(n,group)/n.sum()
            for i,model in enumerate(MODELS):
                seed=rs.SEED+1000*(j+1)+10*width+i
                counts=one_model(w,model,seed)
                for name,k in zip(['fixed','all','trace','fixed_t','all_t'],counts):
                    p=k/ROUNDS
                    rows.append(dict(survey=tag,width=width,groups=len(w),peak=w.max(),
                         effective=1./(w@w),model=model,seed=seed,reps=ROUNDS,draws=DRAWS,test=name,
                         events=k,rate=p,mc=np.sqrt(p*(1.-p)/ROUNDS)))
            print(tag,width,'completed',flush=True)
    data=pd.DataFrame(rows)
    print(data[data.test.eq('all')].pivot(index=['survey','width'],columns='model',values='rate'))
    write_csv(s.s.c.OUT/'moving_sign_sim.csv',data)


if __name__=='__main__':
    run()
