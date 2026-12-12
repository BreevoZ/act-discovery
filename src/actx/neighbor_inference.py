"""M conditional spatial coverage with known Gaussian correlations on the actual positions."""
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.sparse import csr_matrix
from .neighbor_stats import oriented,common,weights,SIGNS
from .neighbor_measure import select
from .surroundings import wh_table
from .measure import sky_blocks
from .fetch import ROOT


def correlated(W,*components):
    """Covariance of the estimator and all leave-outs under known random effects."""
    C=np.zeros((len(W),len(W)))
    for labels,scale in components:
        _,j=np.unique(labels,return_inverse=True)
        row=np.arange(len(j))
        A=csr_matrix((np.broadcast_to(scale,j.shape),(j,row)),shape=(j.max()+1,len(j)))
        X=A@W.T
        C+=X.T@X
    return C


def coverage(C,dof,seed,delta=0.,draws=40000):
    evals,b=np.linalg.eigh(C)
    assert evals.min()>-1.e-8*evals.max()
    rng=np.random.default_rng(seed)
    vals=(b*np.sqrt(np.maximum(evals,0.)))@rng.normal(size=(len(C),draws))
    vals[0]+=delta
    err=vals[0]-delta
    se=vals[1:].std(axis=0)*np.sqrt(len(vals)-2)
    true=np.sqrt(C[0,0])
    return dict(delta=delta,draws=draws,recovery=vals[0].mean(),true_se=true,empirical_se=err.std(),
                rms_ratio=np.sqrt(np.mean(se**2))/true,coverage=(abs(err/se)<=t.ppf(.975,dof)).mean(),
                rejected=(abs(vals[0]/se)>t.ppf(.975,dof)).mean())


def main():
    w=wh_table()
    p=select(w)
    a=oriented(w,p)
    k,g,s,_=common(a)
    block=sky_blocks(a.ra.values[k],a.dec.values[k])
    ij=a.i.values[k]
    f=a.mass.values[k]
    ra=w.ra.values[ij]
    dec=w.dec.values[ij]
    cells=np.unique(block)
    W=weights(s,g,block,cells)*SIGNS[g]
    terms=[(ij,.6+f*f*.3),(k//2,.7)]
    more=[(sky_blocks(ra,dec,1.,.47),.65)]
    wide=[(sky_blocks(ra,dec,17.,8.2),.65)]
    rows=[]
    for j,(name,args) in enumerate([('individual',[(k,1.)]),('repeated',terms),
                                   ('one_degree',terms+more),('seventeen_degree',terms+more+wide)]):
        C=correlated(W,*args)
        rows.append(dict(model=name,**coverage(C,len(cells)-1,8834+j)))
        # A known constant increment in compact middle. Its response is
        # exactly 1 in each draw by normalization of the estimator.
        shift=(W@(g==0))*.05
        np.testing.assert_allclose(shift,.05,atol=1.e-14)
        rows.append(dict(model=name,**coverage(C,len(cells)-1,9815+j,delta=shift[0])))
    result=pd.DataFrame(rows)
    print(result.round(6).to_string(index=False))
    result.to_csv(ROOT/'results/neighbor_coverage.csv',index=False,float_format='%.10g')


if __name__=='__main__':
    main()
