"""Z115. Refit the northern 289-model weighting rule on simulated Bernoulli draws."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from . import racs_noise_population as u,racs_peak_transfer as t

N=8


def lattice(vals,y,grid=t.LATTICE,check=False):
    """Traverse by low-band rows, reversing alternate rows for efficient warm starts."""
    p,q,x,z=vals.T
    energy=np.empty(len(grid))
    warm=None
    for row,level in enumerate(np.unique(grid[:,0])):
        low=x-level*(x-p)
        flux=np.exp(low)
        ids=np.flatnonzero(grid[:,0]==level)
        for j in ids[::-1] if row%2 else ids:
            mid=z-grid[j,1]*(z-q)
            mat=u.a.base(flux,(mid-low)/u.a.L)
            beta=u.b.f.fit(mat,y,warm)
            eta=mat@beta
            energy[j]=np.logaddexp(0.,eta).sum()-y@eta+.5*(beta[1:]@beta[1:])
            if check and j%24==0:
                fresh=u.b.f.fit(mat,y)
                np.testing.assert_allclose(mat@fresh,eta,atol=1.e-6)
            warm=beta
    weights=t.weights(grid,energy)[:,1]
    return weights,energy


def one(sample,rep,fit=lattice):
    y,z=u.draw(sample,rep)
    rows=[]
    grid=t.LATTICE
    for key in u.CASES:
        vals,g,_,_=u.data(sample,z,key)
        w,energy=fit(vals[g],y[g],check=(rep==0))
        q=np.argmax(w)
        good=np.logical_and(grid>=0.,grid<=1.).all(axis=1)
        peak=(grid==1.).all(axis=1)
        rows.append(dict(rep=rep,case=key,n=g.sum(),events=int(y[g].sum()),
             low=w@grid[:,0],mid=w@grid[:,1],eff=1./(w@w),above1=w[grid[:,0]>1.].sum(),
             edge=w[np.isin(grid,[t.GRID[0],t.GRID[-1]]).any(axis=1)].sum(),
             best_low=grid[q,0],best_mid=grid[q,1],maximum=w.max(),
             improve_pp=energy[peak].item()-energy.min(),improve_unit=energy[good].min()-energy.min()))
    print('completed weight replicate',rep,flush=True)
    return rows


def summarize():
    tab=pd.concat([pd.read_csv(u.b.ROOT/'results'/f'racs_noise_weights_{i}.csv')
                   for i in range(N)],ignore_index=True)
    ref=pd.read_csv(u.b.ROOT/'results/racs_peak_transfer_fits.csv')
    threshold=ref.loc[(ref.job==-1)&(ref.model=='wide'),'low'].item()
    if set(tab.case)!=set(u.CASES) or not np.isfinite(tab.low).all():
        raise ValueError('coverage')
    obs=pd.read_csv(u.b.ROOT/'results/racs_noise_population.csv').set_index(['rep','case']).sort_index()
    actual=tab.set_index(['rep','case']).sort_index()
    np.testing.assert_array_equal(obs[['n','events']],actual[['n','events']])
    out=[]
    for case,x in tab.groupby('case',sort=False):
        np.testing.assert_array_equal(x.rep,np.arange(u.NREPS))
        out.append(dict(case=case,n=len(x),low=x.low.mean(),mid=x.mid.mean(),
                       sd=x.low.std(ddof=1),q05=x.low.quantile(.05),q50=x.low.median(),
                       q95=x.low.quantile(.95),mass=x.above1.mean(),past=(x.low>1.).sum(),
                       reference=threshold,above=(x.low>=threshold).sum(),
                       edge=x.edge.mean(),eff=x.eff.mean()))
    u.save('weights_summary',out)
    print(pd.DataFrame(out).round(4).to_string(index=False))


def run():
    parser=argparse.ArgumentParser()
    parser.add_argument('--block',type=int,choices=range(N))
    parser.add_argument('--summary',action='store_true')
    args=parser.parse_args()
    if args.summary:
        summarize()
        return
    sample=u.parent()
    length=u.NREPS//N
    for block in range(N) if args.block is None else [args.block]:
        ids=range(block*length,(block+1)*length)
        with ThreadPoolExecutor(max_workers=3) as pool:
            rows=[row for part in pool.map(lambda rep:one(sample,rep),ids) for row in part]
        u.save('weights_'+str(block),rows)
        print('checkpoint',block,flush=True)
    if args.block is None:
        summarize()


if __name__=='__main__':
    run()
