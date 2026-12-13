"""Z24b. Project a common piecewise-linear even trend into the two LRG slopes."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_bound_sky as sky
from .compact import signature,write_csv
from .pair_reference import cached
from .cmass_moments import merge_blocks
from .inference import group_sum

OUT=sky.OUT
KNOT=np.array([0.,.5,1.,1.5,2.,2.5,3.,4.])
NAMES=['zero','selected']


def ramps(m):
    x=np.asarray(m)
    if x.ndim!=1 or (x<0).any() or not np.isfinite(x).all():
        raise ValueError('magnitude')
    return np.clip(x[:,None]-KNOT[:-1],0.,np.diff(KNOT))


def moments(q,z,y,w):
    """Partial out arbitrary nuisance coefficients per area."""
    x=np.column_stack([q,ramps(abs(q))])
    u=x-z@np.linalg.lstsq(z,x,rcond=1.e-10)[0]
    if abs(z.T@u).max()>2.e-8*len(q) or abs(z.T@w).max()>1.e-6:
        raise ArithmeticError('fixed effects')
    return dict(gram=u.T@u,rhs=u.T@y,response=w.T@x,actual=w.T@y)


def collect():
    tab,q,block,by,info,weights=sky.d.prepare()
    j=sky.d.locked(info)
    w=np.ascontiguousarray(weights[:,[0,j]])
    def build():
        t=sky.ap.sky_values(tab)
        def single(k):
            idx=by[k]
            z,_=sky.d.b.graph.nuisance(tab.iloc[idx],q[idx])
            return dict(block=k,**moments(q[idx],z,t[idx],w[idx]))
        with ThreadPoolExecutor(max_workers=sky.d.WORKERS) as pool:
            return sky.ap.d.stack(list(pool.map(single,block)))
    key=signature(Path(__file__),Path(sky.ap.__file__),sky.d.key(),sky.ap.d.d.key('lrg'),w,KNOT)
    z=cached(sky.BASE/'curve.npz',key,build)
    np.testing.assert_array_equal(z['block'],block)
    np.testing.assert_allclose(z['response'][:,:,0],info['exposure'][:,[0,j]],atol=1.e-6)
    ref=pd.read_csv(OUT/'even_bound_scores.csv').sort_values(['penalty','block'])
    for k,field in enumerate(sky.ap.FIELDS):
        for i,radius in enumerate(sky.ap.RADII):
            np.testing.assert_allclose(z['actual'][:,:,2*k+i],ref[field+str(radius)].values.reshape(2,-1).T,
                                       atol=1.e-7,rtol=1.e-9)
    return z


def solve(gram,rhs):
    g=gram.sum(axis=0)
    if np.linalg.cond(g)>1.e7:
        raise ArithmeticError('weakly identified curve')
    inv=np.linalg.inv(g)
    beta=inv@rhs.sum(axis=0)
    infl=inv@(rhs-gram@beta)
    np.testing.assert_allclose(infl.sum(axis=0),0.,atol=1.e-9)
    return beta,infl


def transfer(gram,rhs,row):
    """Use rows with zero first coefficient for the even part only.

    Conditional optical design. The held-out prediction is a linear
    statistic in the outcomes, with every training area's influence
    summed over all the fits that used it.
    """
    full,inf=solve(gram,rhs)
    out=np.zeros((row.shape[1],full.shape[-1]))
    h=np.zeros((len(gram),)+out.shape)
    for i in range(len(gram)):
        train=np.arange(len(gram))!=i
        c,g=solve(gram[train],rhs[train])
        out+=row[i]@c
        h[train]+=row[i]@g
    np.testing.assert_allclose(h.sum(axis=0),0.,atol=1.e-9)
    return (row.sum(axis=0)@full,row.sum(axis=0)@inf),(out,h)


def se(x):
    return np.linalg.norm(x,axis=0)*np.sqrt(len(x)/(len(x)-1.))


def lines(meta,a,error,n):
    for k,field in enumerate(sky.ap.FIELDS):
        for i,radius in enumerate(sky.ap.RADII):
            p=2*k+i
            yield dict(**meta,field=field,radius=radius,value=a[p],se=error[p],regions=n,
                       p=2*student.sf(abs(a[p])/error[p],n-1))


def compute(z):
    curves=[]
    forecast=[]
    for width in [6.,18.]:
        ids=merge_blocks(z['block'],width,0.)
        g,r,x,y=(group_sum(z[key],ids) for key in ['gram','rhs','response','actual'])
        n=len(g)
        beta,infl=solve(g,r)
        points=np.vstack([np.eye(len(KNOT)),np.column_stack([np.zeros(len(KNOT)-1),ramps(KNOT[1:])])])
        values=points@beta
        noise=se(points@infl)
        for i,(a,e) in enumerate(zip(values,noise)):
            role='signed' if not i else ('derivative' if i<len(KNOT) else 'level')
            ix=i if i<len(KNOT) else i-len(KNOT)+1
            meta=dict(width=width,kind=role,lo=KNOT[ix-1] if role=='derivative' else 0.,hi=KNOT[ix])
            curves.extend(lines(meta,a,e,n))
        den=x[:,:,0].sum(axis=0)
        actual=y.sum(axis=0)/den[:,None]
        # Residualize on the same total slope within areas, treating the design as fixed.
        influence=(y-x[:,:,0,None]*actual)/den[None,:,None]
        x=x/den[None,:,None]
        x[:,:,0]=0.
        total=x.sum(axis=0)
        sup=np.sum(abs(total),axis=1)
        ref=pd.read_csv(OUT/'even_bound_design.csv')
        bound=ref[(ref.penalty==0.)|ref.chosen].common.values
        if (sup>bound+1.e-8).any():
            raise ArithmeticError('spline basis exceeded sharp bound')
        for label,(leak,scores) in zip(['same','held_out'],transfer(g,r,x)):
            if label=='held_out' and width!=18.:
                continue
            for k,name in enumerate(NAMES):
                for key,mu,v in [('leak',leak,scores),('corrected',actual-leak,influence-scores)]:
                    meta=dict(width=width,design=name,fit=label,kind=key,spline=sup[k] if label=='same' else abs(x[:,k]).sum(),
                              single_common=bound[k])
                    forecast.extend(lines(meta,mu[k],se(v)[k],n))
    return pd.DataFrame(curves),pd.DataFrame(forecast)


def run():
    z=collect()
    a,b=compute(z)
    write_csv(OUT/'even_curve_terms.csv',a)
    write_csv(OUT/'even_curve_bias.csv',b)
    print(a[(a.width==6)&(a.radius==1.5)&(a.field=='B')][
          ['kind','lo','hi','value','se','p']].round(6).to_string(index=False))
    print(b[(b.width==18.)&(b.radius==1.5)&b.field.isin(['B','T'])][
          ['design','fit','kind','field','spline','value','se']].to_string(index=False))


if __name__=='__main__':
    run()
