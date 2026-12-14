"""Z44e. Construct a matched packing certificate using no optimizer in validation."""
from contextlib import ExitStack
import warnings
import numpy as np
import pandas as pd
from scipy.optimize import linprog,OptimizeWarning
from scipy.sparse import csc_matrix
from . import exclusion_certificate as c,exclusion_verify as v
from .compact import staging

x,r,d=c.x,c.r,v.d


def linear(a):
    """Try the dual cover problem. Accept a rounded answer only after exact checks."""
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',category=OptimizeWarning,
                           message='Unrecognized options detected.*')
        fit=linprog(-np.ones(len(a)),csc_matrix(a.T,dtype=float),np.ones(a.shape[1]),
            method='highs-ds',options=dict(time_limit=20.,threads=1,parallel=False))
    if not fit.success:
        raise ValueError(fit.message)
    use=np.flatnonzero(fit.x>.5)
    if np.any(a[use].sum(axis=0)>1):
        raise ValueError('nonintegral certificate')
    return use


def fill(name,z,image,codes,search,out):
    ids,ip,pix,_,_=c.render(c.GRID,image,z)
    n=len(ids)
    req=z['private']>0
    _,first,_=c.private(ip,pix,np.ones(len(req),bool),n)
    remain=c.private(ip,pix,req,n)[0]==0
    pick=[first[req]]
    ok=remain[pix]
    site=np.repeat(np.arange(len(req),dtype=np.int32),np.diff(ip))[ok]
    member=pix[ok]
    region=z['component'][site]
    for i in np.unique(region):
        use=region==i
        pixel,rows=np.unique(member[use],return_inverse=True)
        col,cols=np.unique(site[use],return_inverse=True)
        a=np.zeros((len(pixel),len(col)),bool)
        a[rows,cols]=True
        ref=search.loc[i]
        solver=int(ref.lower!=ref.upper)
        choose=linear(a) if solver else c.pack(a)
        if len(choose)!=ref.minimum or (a[choose].sum(axis=0)>1).any():
            raise ArithmeticError('lower bound')
        pick.append(pixel[choose])
        out['dual'].append(dict(mask=name,component=i,linear_program=solver,count=len(choose)))
    # Associate each marker with the unique selected disk that contains it.
    p=np.concatenate(pick)
    if np.unique(p).size!=len(codes) or p.size!=len(codes):
        raise ArithmeticError('unequal bounds')
    active=np.zeros(n,bool)
    active[p]=True
    key=np.searchsorted(d.NOMINAL,np.rint(z['radius']/(2.*x.SCALE)).astype(int))
    all_codes=key*d.STRIDE+z['y'].astype(np.int64)*d.NX+z['x']
    order=np.argsort(all_codes)
    idx=order[np.searchsorted(all_codes[order],codes)]
    np.testing.assert_array_equal(all_codes[idx],codes)
    per_disk=np.add.reduceat(active[pix].astype(np.int32),ip[:-1])
    if per_disk.max()>1 or not np.all(per_disk[idx]==1):
        raise ArithmeticError('intersection')
    marker=np.minimum.reduceat(np.where(active[pix],pix,n),ip[:-1])
    return ids[marker[idx]]


def run():
    x.pr.check_inputs(x.FILES)
    h=pd.read_csv(r.OUT/'exclusion_search.csv')
    out=dict(dual=[],verify=[])
    codes=np.load(d.PATH,allow_pickle=False)
    marks=[]
    with ExitStack() as stack:
        _,images=x.load(stack)
        for k,(name,z) in enumerate(zip(x.NAMES,x.collect(read_only=True))):
            sel=codes//d.STRIDE==0
            marks.append(fill(name,z,images[1+k]==129,codes[sel if k==0 else ~sel],
                      h[h['mask']==name].set_index('component'),out))
        proof=np.concatenate(marks).astype('<u4')
        with staging(v.PROOF) as f:
            np.save(f,proof,allow_pickle=False)
            f.flush()
            for k,name in enumerate(x.NAMES):
                rows=v.check(name,images[k+1]==129,d.PATH,f.name)
                print(rows,flush=True)
                out['verify'].extend(rows)
    r.finish(out)


if __name__=='__main__':
    run()
