"""T. Finite-cell rank inference under known population moment matrices."""
from concurrent.futures import ProcessPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import chi2
from .response_rank import test_rank,variance,evaluate
from .response_analysis import Experiment,OUT


def closest(M,s):
    """Estimate one rank-deficient population. Not a least-favorable test."""
    r=test_rank(M,s,tol=1.e-8)
    v=np.array([r['v'+str(j)] for j in range(M.shape[1])])
    W=variance(s)
    q,w=evaluate(M,W,v[None,:])
    # Mahalanobis projection onto the restriction M v=0.
    shift=np.einsum('ajbk,b,k->aj',W,w[0],v)
    null=M-shift
    np.testing.assert_allclose(null@v,0.,atol=1.e-11)
    np.testing.assert_allclose(q,r['q_high'],atol=1.e-8)
    return null,v,q.item()


def populations(M,s):
    null,v,q=closest(M,s)
    zero=M.copy()
    zero[:,0]=0.
    weak=M.copy()
    weak[:,2]=-1.3*weak[:,1]
    return [('closest',null,v),('no_signal',zero,np.array([1.,0.,0.])),
            ('dependent',weak,np.array([0.,1.3,1.])),('measured',M,v)],q


def noise(kind,s,gen):
    n=len(s)
    if kind=='pairs':
        return s[gen.integers(n,size=n)]*np.sqrt(n/(n-1))
    if kind=='gaussian':
        x=gen.normal(size=n)
    elif kind=='heavy':
        x=gen.standard_t(4,size=n)/np.sqrt(2.)
    elif kind=='sign':
        x=gen.choice([-1.,1.],n)
    elif kind=='skew':
        x=gen.exponential(size=n)-1.
    elif kind=='common':
        # One missing fluctuation aligned with the leading geographic mode.
        z=gen.normal(size=n)
        h=s.reshape(n,-1)
        a=np.linalg.svd(h/np.linalg.norm(h,axis=0),full_matrices=False)[0][:,0]
        x=z+a*gen.normal()*1.5
    else:
        raise ValueError(kind)
    return s*x[:,None,None]*np.sqrt(n/(n-1))


def thresholds(M,s,thresholds):
    """Stop once every membership decision is settled, retaining the worst case."""
    left=np.zeros(len(thresholds),bool)
    right=~left
    for cut in thresholds:
        i=thresholds==cut
        if (left[i]==right[i]).all():
            continue
        r=test_rank(M,s,tol=1.e-6,threshold=cut)
        left|=r['q_low']>thresholds
        right&=r['q_high']>=thresholds
    return left,right


def simulate(args):
    s,name,key,noise_type,M,v,q,n,seed=args
    gen=np.random.default_rng(seed)
    d=len(M)
    t=np.array([chi2.isf(.05,d),chi2.isf(.0125,d),q])
    yes=np.zeros(len(t),int)
    at_most=yes.copy()
    expected=yes.copy()
    for i in range(n):
        u=noise(noise_type,s,gen)
        observed=M+u.sum(axis=0)
        residual=u-u.mean(axis=0)
        lower,upper=thresholds(observed,residual,t)
        value=evaluate(observed,variance(residual),v[None,:])[0][0]
        assert not np.any(lower&(value<t-1.e-7))
        yes+=lower
        at_most+=upper
        expected+=value>=t
    rec=dict(field=name,d=d,population=key,noise=noise_type,N=n,seed=seed,q_data=q)
    for j,k in enumerate(['05','0125','data']):
        rec['reject_'+k]=yes[j]/n
        rec['ambiguous_'+k]=at_most[j]-yes[j]
        rec['direction_'+k]=expected[j]/n
        rec['se_'+k]=np.sqrt((yes[j]/n)*(1.-yes[j]/n)/n)
    return rec


def main():
    exp=Experiment()
    jobs=[]
    for name in ['y','k']:
        t=exp.groups(name,d=4)
        M=t.cov[:-3,-3:]
        s=t.scores[:,:-3,-3:]
        cases,q=populations(M,s)
        for key,p,v in cases:
            for noise_type in (['gaussian','pairs','sign','heavy','skew','common'] if key=='closest'
                                else ['gaussian','pairs']):
                n=10000 if (key=='closest' and noise_type in ['gaussian','pairs']) else 2500
                jobs.append((s,name,key,noise_type,p,v,q,n,919300+len(jobs)))
    del exp
    start=monotonic()
    results=[]
    with ProcessPoolExecutor(5) as pool:
        for row in pool.map(simulate,jobs):
            print(row['field'],row['population'],row['noise'],row['N'],row['reject_05'],row['reject_data'],
                  row['direction_05'],round(monotonic()-start,2),flush=True)
            results.append(row)
    pd.DataFrame(results).to_csv(OUT/'response_calibration.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

