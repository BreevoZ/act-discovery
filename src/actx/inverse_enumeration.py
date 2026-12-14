"""Z36. Check retained-only correction of moments against all possible small catalogs."""
from itertools import product
import numpy as np
import pandas as pd
from . import thin_enumeration as e
from .compact import write_csv

SEED=153012
DESIGNS=['complete','half','varying','mixture','single']


def inclusion(n,design):
    if not 2<=n<=9:
        raise ValueError('number of sources')
    draws=np.array(list(product((0,1),repeat=n)),float)
    def independent(p):
        p=np.broadcast_to(p,(n,))
        return np.where(draws==1,p,1.-p).prod(axis=1)
    if design=='complete':
        prob=independent(1.)
    elif design=='half':
        prob=independent(.5)
    elif design=='varying':
        prob=independent(np.linspace(.2,.8,n))
    elif design=='mixture':
        prob=.5*(independent(.22)+independent(.78))
    elif design=='single':
        prob=(draws.sum(axis=1)==1)/n
    else:
        raise ValueError('design')
    keep=prob>0.
    np.testing.assert_allclose(prob.sum(),1.,atol=1.e-12)
    return np.column_stack([np.ones(keep.sum()),draws[keep]]),prob[keep]


def tuples(draws,prob):
    """Probability all identities in each ordered tuple occur, exact under the design."""
    if not (draws[:,0]==1.).all():
        raise ValueError('random reference')
    first=prob@draws
    pair=draws[:,:,None]*draws[:,None,:]
    three=pair[:,:,:,None]*draws[:,None,None,1:]
    def correct(x):
        chance=np.tensordot(prob,x,axes=1)
        return np.divide(x,chance,out=np.zeros_like(x),where=chance>0.),chance
    v2,p2=correct(pair)
    v3,p3=correct(three)
    return first,v2,v3,p2,p3


def terms(data):
    raw,center,mean,source,sky,pi=data
    w=raw-center@mean
    g=np.einsum('api,pq,bqj->abij',source,pi,source)
    b=np.einsum('api,pq,qf->aif',source,pi,sky)
    k=np.einsum('abp,cpi->abci',w,source)
    return g,b,k


def retained(draws,p,g,b,k):
    """Multiply by inverse inclusion once per appearance then remove each repeated excess."""
    n=len(p)-1
    mask=draws/p
    real=mask[:,1:]
    pair=mask[:,:,None]*mask[:,None,:]
    three=pair[:,:,:,None]*real[:,None,None,:]
    gram=np.einsum('dab,abij->dij',pair[:,1:,1:],g)
    rhs=np.einsum('da,aif->dif',real,b)
    proj=np.einsum('dabc,abci->di',three,k)
    m=np.arange(n)
    diag=np.einsum('da,aij->dij',real**2*(1.-p[1:]),g[m,m])
    same1=np.einsum('dab,abi->di',real[:,:,None]**2*(1.-p[1:,None])*mask[:,None,:],k[m+1,:,m])
    same2=np.einsum('dab,abi->di',real[:,:,None]**2*(1.-p[1:,None])*mask[:,None,:],k[:,m+1,m].transpose(1,0,2))
    return gram,gram-diag,rhs,proj,proj-same1-same2


def analyze(geometry,design):
    n=len(geometry[3])
    g,b,k=terms(geometry)
    gram=g.sum(axis=(0,1))
    rhs=b.sum(axis=0)
    test=k.sum(axis=(0,1,2))
    full=test@np.linalg.solve(gram,rhs)
    draws,prob=inclusion(n,design)
    p,two,three,p2,p3=tuples(draws,prob)
    mat,corrected,xy,x,kc=retained(draws,p,g,b,k)
    exactg=np.einsum('dab,abij->dij',two[:,1:,1:],g)
    exactk=np.einsum('dabc,abci->di',three,k)
    def avg(x):
        return np.tensordot(prob,x,axes=1)
    def err(x,y):
        return abs(avg(x)-y).max()
    np.testing.assert_allclose(avg(xy),rhs,atol=2.e-10)
    if design in ['half','varying','complete']:
        np.testing.assert_allclose(corrected,exactg,atol=2.e-10)
        np.testing.assert_allclose(kc,exactk,atol=2.e-10)
    if design!='single':
        np.testing.assert_allclose(avg(exactg),gram,atol=2.e-10)
        np.testing.assert_allclose(avg(exactk),test,atol=2.e-10)
    roots=np.linalg.eigvalsh(corrected)
    active=roots[:,0]>1.e-9
    nonsingular=np.min(abs(roots),axis=1)>1.e-9
    summary=dict(design=design,states=len(prob),truth=full[0],injection=full[1],n=n,
        p_min=p[1:].min(),p_max=p[1:].max(),min_pair=p2.min(),min_three=p3.min(),
        rhs_error=err(xy,rhs),g_raw=err(mat,gram),g_corrected=err(corrected,gram),
        k_raw=err(x,test),k_corrected=err(kc,test),g_tuples=err(exactg,gram),
        k_tuples=err(exactk,test),eig_min=roots.min(),singular=prob[~nonsingular].sum(),
        indefinite=prob[roots[:,0]<-1.e-9].sum(),positive=prob[active].sum())
    if design!='single':
        expected=avg(kc)@np.linalg.solve(avg(corrected),avg(xy))
        if design!='mixture':
            np.testing.assert_allclose(expected,full,atol=2.e-10)
        summary.update(moment_pred=expected[0],moment_inj=expected[1])
    if np.any(active):
        actual=np.einsum('ni,nif->nf',kc[active],np.linalg.solve(corrected[active],xy[active]))
        observed=prob[active]@actual/prob[active].sum()
        summary.update(cond_pred=observed[0],cond_inj=observed[1])
    return summary


def run():
    rows=[]
    for seed in range(SEED,SEED+12):
        data=e.example(seed)
        for design in DESIGNS:
            rows.append(dict(seed=seed,**analyze(data,design)))
    t=pd.DataFrame(rows)
    print(t.groupby('design')[['g_corrected','k_corrected','k_tuples','singular',
          'indefinite','positive']].mean().to_string())
    write_csv(e.OUT/'inverse_enumeration.csv',t)


if __name__=='__main__':
    run()
