"""Z115. Optional bounded CUDA implementation. Keep the CPU reference block."""
import argparse
import time
import numpy as np
import pandas as pd
from . import racs_noise_weights as w
from .gpu_kernel import kernel

t,u=w.t,w.u
SHARDS=4


def sizes(n,m):
    return [8*i for i in (5*n,2*m,9*m,m*SHARDS*55)]


def evaluate(calc,observed,y,grid):
    n=len(observed)
    m=len(grid)
    if observed.shape!=(n,4) or grid.shape!=(m,2) or not np.isin(y,[0.,1.]).all():
        raise ValueError('data')
    data=np.ascontiguousarray(np.vstack([observed.T,y]),np.float64)
    grid=np.ascontiguousarray(grid,np.float64)
    out=np.empty((m,SHARDS,55),np.float64)
    i,j=np.tril_indices(9)
    def compute(beta,skip=False):
        if beta.shape!=(m,9) or not np.isfinite(beta).all():
            raise ValueError('coefficients')
        calc((m,SHARDS,1),(128,1,1),[n,SHARDS],
             [data,grid,np.ascontiguousarray(beta,np.float64)],out,skip=2 if skip else 0)
        s=out.sum(axis=1)
        h=np.empty((m,9,9))
        h[:,i,j]=h[:,j,i]=s[:,10:]
        h+=np.diag(np.r_[0.,np.ones(8)])
        g=s[:,1:10].copy()
        g[:,1:]+=beta[:,1:]
        return s[:,0]+.5*np.sum(beta[:,1:]**2,axis=1),g,h
    return compute


def solve(compute,initial):
    prev=initial.copy()
    current=initial.copy()
    old=np.full(len(initial),np.inf)
    for step in range(36):
        value,g,h=compute(current,step>0)
        if not np.isfinite(value).all():
            raise ArithmeticError('energy')
        accept=value<=old+1.e-9
        done=(np.max(abs(g),axis=1)<5.e-8)&accept
        if done.all():
            return current,value,step+1
        bad=~accept
        current[bad]=.5*(current[bad]+prev[bad])
        advance=accept&~done
        prev[advance]=current[advance]
        old[advance]=value[advance]
        if advance.any():
            current[advance]-=np.linalg.solve(h[advance],g[advance,:,None])[:,:,0]
    raise ArithmeticError('CUDA Newton iterations')


def lattice(calc,vals,y,grid=t.LATTICE,check=False):
    calc_model=evaluate(calc,vals,y,grid)
    beta=u.b.f.fit(u.a.base(np.exp(vals[:,0]),(vals[:,1]-vals[:,0])/u.a.L),y)
    state,energy,steps=solve(calc_model,np.tile(beta,(len(grid),1)))
    if check:
        for i in range(0,len(grid),24):
            p,q,x,z=vals.T
            r,s=grid[i]
            low=x-r*(x-p)
            mid=z-s*(z-q)
            mat=u.a.base(np.exp(low),(mid-low)/u.a.L)
            phi=u.b.f.fit(mat,y)
            np.testing.assert_allclose(mat@state[i],mat@phi,atol=1.e-6)
            g=mat.T@(u.expit(mat@state[i])-y)+np.r_[0.,state[i,1:]]
            if abs(g).max()>1.e-7:
                raise ArithmeticError('CPU derivative')
    return t.weights(grid,energy)[:,1],energy


def verify(calc,sample):
    y,z=u.draw(sample,0)
    vals,g,_,_=u.data(sample,z,'selected')
    grid=t.LATTICE
    beta=np.random.default_rng(15433).normal(size=(len(grid),9))
    v,grad,h=evaluate(calc,vals[g],y[g],grid)(beta)
    diff=0.
    p,q,x,r=vals[g].T
    for i,(low,mid) in enumerate(grid):
        first=x-low*(x-p)
        last=r-mid*(r-q)
        mat=u.a.base(np.exp(first),(last-first)/u.a.L)
        eta=mat@beta[i]
        pp=u.expit(eta)
        a=np.logaddexp(0.,eta).sum()-eta@y[g]+.5*(beta[i,1:]@beta[i,1:])
        j=mat.T@(pp-y[g])+np.r_[0.,beta[i,1:]]
        hs=mat.T@((pp*(1.-pp))[:,None]*mat)+np.diag(np.r_[0.,np.ones(8)])
        diff=max(diff,abs(v[i]-a),np.max(abs(grad[i]-j)),np.max(abs(h[i]-hs)))
    if diff>1.e-7:
        raise ArithmeticError('kernel comparison',diff)
    _,cpu=w.lattice(vals[g],y[g])
    _,gpu=lattice(calc,vals[g],y[g],check=True)
    delta=max(abs(cpu-gpu))
    np.testing.assert_allclose(cpu,gpu,rtol=0.,atol=5.e-8)
    print('maximum CPU discrepancies for objective, derivatives and fit energies',diff,delta,flush=True)


def run():
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--block',type=int,choices=range(1,w.N))
    args=parser.parse_args()
    sample=u.parent()
    ref=pd.read_csv(u.b.ROOT/'results/racs_noise_weights_0.csv')
    length=u.NREPS//w.N
    with kernel('peak_score',sizes(len(sample.prob),len(t.LATTICE))) as calc:
        verify(calc,sample)
        def compute(vals,y,check):
            return lattice(calc,vals,y,check=check)
        blocks=[0] if args.check else ([0,args.block] if args.block else range(w.N))
        for block in blocks:
            start=time.monotonic()
            ids=range(block*length,(block+1)*length)
            rows=[row for rep in ids for row in w.one(sample,rep,compute)]
            if not block:
                local=pd.DataFrame(rows)
                np.testing.assert_array_equal(ref.case,local.case)
                cols=[k for k in ref if k!='case']
                change=np.max(abs(ref[cols].values-local[cols].values))
                np.testing.assert_allclose(ref[cols],local[cols],atol=5.e-8,rtol=0.)
                print('reference summary discrepancy',change,flush=True)
            else:
                u.save('weights_'+str(block),rows)
            print('block',block,'seconds',round(time.monotonic()-start,3),flush=True)
    if not args.check and not args.block:
        w.summarize()


if __name__=='__main__':
    run()
