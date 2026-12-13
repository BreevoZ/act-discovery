"""Z19b. Conditional injection tests on the actual design and regional microwave noise."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_sky as sh
from .compact import write_csv

SEED=861401
DRAWS=8192
METHODS=[sh.BASE,'remove_both','remove_old']
SCENARIOS=['null','aligned','shared','measured_even','opposed_even','adaptive_even']
NAMES=['red_B','red_T','reverse_B','reverse_T']


def transfer(g,n):
    """Return score products for unit input RMS in each original target class and cell."""
    a,_=sh.coefficients(g,n)
    ids=[sh.LABELS.index(j) for j in METHODS]
    cols=[sh.LABELS.index(j) for j in [sh.BASE,'old','cross_even']]
    return a[:,ids].T@g@a[:,cols]


def injected(totals,n,even):
    a=totals
    fields=np.ones((1,1,2))
    direction=np.sign(a[:,0,2].sum())
    adapt=np.sign(a[:,0,2])
    terms=[a[:,:,0,None]*0.,a[:,:,0,None]*.04,a[:,:,1,None]*.04,
           a[:,:,2,None]*even,.20*a[:,:,2,None]*direction,.20*a[:,:,2,None]*adapt[:,None,None]]
    z=np.stack([x*fields for x in terms],axis=1)
    np.testing.assert_allclose(z[:,1,0,0],.04*n,atol=1.e-9)
    np.testing.assert_allclose(z[:,2,2],0.,atol=1.e-9)
    np.testing.assert_allclose(z[:,3:,1],0.,atol=1.e-9)
    return z


def components():
    pieces={}
    idx=[sh.LABELS.index(j) for j in METHODS]
    for name,z,_ in sh.d.collect():
        block,n,x=sh.reduce(z)
        n=n[:,0,sh.B]
        gram=np.stack([transfer(g,m) for g,m in zip(z['gram'][:,0],n)])
        even=x[:,0,sh.LABELS.index('cross_even'),:2,0].sum(axis=0)/n.sum()
        alt=injected(gram,n,even)
        noise=x[:,0][:,idx][:,:,:2,0]
        pieces[name]=block,n,np.concatenate([noise[:,None],alt],axis=1)
    pools=[sh.pool([pieces[k] for k in names]) for names in sh.POOLS.values()]
    blocks=np.unique(np.concatenate([z[0] for z in pools]))
    q=np.zeros((len(blocks),len(NAMES)))
    terms=np.zeros((len(blocks),1+len(SCENARIOS),len(METHODS),len(NAMES)))
    for j,(b,n,x) in enumerate(pools):
        ix=np.searchsorted(blocks,b)
        q[ix,2*j:2*j+2]=n[:,None]
        terms[ix,:,:,2*j:2*j+2]=x
    scale=q.sum(axis=0)
    obs=terms[:,0]
    noise=obs-q[:,None,:]*(obs.sum(axis=0)/scale)
    return blocks,q,terms[:,1:],noise


def decisions(p):
    """Holm step-down rejection, preserving the original column order."""
    order=np.argsort(p,axis=-1)
    sorted_p=np.take_along_axis(p,order,axis=-1)
    yes=np.logical_and.accumulate(sorted_p*np.arange(p.shape[-1],0,-1)<=.05,axis=-1)
    return np.take_along_axis(yes,np.argsort(order,axis=-1),axis=-1)


def simulate(n,signal,noise,draws=DRAWS):
    # All columns use the same sign on a region in a given draw.
    rng=np.random.default_rng(SEED)
    sizes=(n>0).sum(axis=0)
    df=sizes-1
    den=n.sum(axis=0)
    truth=signal.sum(axis=0)/den
    null=noise/den
    a=signal/den
    fraction=n/den
    data=[]
    for start in range(0,draws,128):
        count=min(draws-start,128)
        signs=2.*rng.integers(0,2,(count,len(n)))-1.
        e=np.einsum('br,rmf->bmf',signs,null)
        mu=truth[None]+e[:,None]
        # Sum squared regional residuals without expanding a five-dimensional cube.
        power=(null**2).sum(axis=0)+(a*a).sum(axis=0)
        cross=np.einsum('br,rsmf->bsmf',signs,a*null[:,None])
        design=np.einsum('br,rmf->bmf',signs,null*fraction[:,None,:])
        linear=(a*fraction[:,None,None,:]).sum(axis=0)+design[:,None]
        ss=power+2*cross-2*mu*linear+mu**2*(fraction*fraction).sum(axis=0)
        if (ss<=0.).any():
            raise ArithmeticError('degenerate score')
        se=np.sqrt(ss*sizes/df)
        if not start:
            x=a+signs[0,:,None,None,None]*null[:,None]
            direct=np.linalg.norm(x-fraction[:,None,None]*mu[0],axis=0)
            np.testing.assert_allclose(se[0],direct*np.sqrt(sizes/df))
        p=student.sf(mu/se,df)
        data.append(decisions(p))
    ok=np.concatenate(data)
    rows=[]
    for j,scenario in enumerate(SCENARIOS):
        for k,method in enumerate(METHODS):
            test=ok[:,j,k]
            for col,key in enumerate(NAMES):
                rows.append(dict(scenario=scenario,method=method,test=key,draws=draws,
                        injected=truth[j,k,col],rejection=test[:,col].mean(),
                        any_rejection=test.any(axis=1).mean(),all_rejection=test.all(axis=1).mean()))
    return pd.DataFrame(rows)


def run():
    block,n,signal,noise=components()
    t=simulate(n,signal,noise)
    write_csv(sh.d.OUT/'shell_injection.csv',t)
    print(t[t.method==sh.BASE].round(6).to_string(index=False))


if __name__=='__main__':
    run()
