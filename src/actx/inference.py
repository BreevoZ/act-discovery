"""Block statistics, orientation templates and weights, independent of any fitted y."""
import numpy as np
from .measure import PRIMARY


def phase(df, name):
    theta=np.deg2rad(df[name+'_THETA'].to_numpy(dtype=float))
    if name=='SLOSH':
        return -np.exp(-1j*theta)
    if name=='ELLIPTICITY':
        return np.exp(-2j*theta)
    return 1j*np.exp(int(name[1])*1j*theta)


def weight(df, how='count', name=None):
    if how=='equal':
        return np.ones(len(df))
    w=np.sqrt(np.minimum(df.CTS500.to_numpy(dtype=float),400)/100)
    if how=='count':
        return w
    p=df[name+'_THETA_POS'].to_numpy(dtype=float)
    n=df[name+'_THETA_NEG'].to_numpy(dtype=float)
    m=PRIMARY.index(name)+1 if name in PRIMARY else int(name[1])
    if how=='raw':
        width=(np.abs(p)+np.abs(n))/2
    elif how=='width':
        width=np.abs(p-n)/2
    elif how=='wrap':
        width=(abs((p*m+180)%360-180)+abs((n*m+180)%360-180))/(2*m)
    else:
        raise ValueError(how)
    s=np.minimum(np.deg2rad(m*width),np.pi/np.sqrt(3))
    return w*np.exp(-.5*np.nan_to_num(s,nan=np.pi/np.sqrt(3))**2)


def group_sum(x,block):
    x=np.asarray(x)
    levels,idx=np.unique(block,return_inverse=True)
    y=np.zeros((len(levels),*x.shape[1:]),dtype=np.result_type(x,float))
    np.add.at(y,idx,x)
    return y


def ratio_se(x,d,block):
    """CR1 delta-method uncertainty for a ratio of two sums, allowing within-block covariance."""
    x,d=np.asarray(x),np.asarray(d)
    mu=x.sum(axis=0)/d.sum(axis=0)
    residual=group_sum(x-d*mu,block)
    n=len(residual)
    return mu,np.sqrt(n/(n-1)*np.sum(residual**2,axis=0))/abs(d.sum(axis=0))


def block_draws(terms, draws=99999, seed=2031, sign=True):
    """Random sign totals or bootstrap totals on pre-aggregated blocks."""
    rng=np.random.default_rng(seed)
    n=len(terms)
    out=[]
    while draws:
        b=min(draws,2048)
        if sign:
            a=2*rng.integers(2,size=(b,n),dtype=np.int8)-1
        else:
            a=rng.multinomial(n,np.full(n,1/n),size=b)
        out.append(a@terms)
        draws-=b
    return np.concatenate(out)


def random_sign_p(terms, draws=99999,seed=2031):
    """Use >= including discrete ties. Conservative plus-one Monte Carlo adjustment."""
    vals=block_draws(terms,draws,seed)
    limit=np.abs(np.sum(terms,axis=0))
    return (1+np.sum(np.abs(vals)>=limit*(1-1e-12),axis=0))/(draws+1)


def holm(p):
    p=np.asarray(p)
    order=np.argsort(p)
    adjusted=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
    return adjusted[np.argsort(order)]


def summarize(values,weights,block,denom=None,draws=0):
    """Location, error, signal/error and influence for a vector, plus optional bootstrap."""
    v=np.asarray(values)
    w=np.asarray(weights)
    d=w if denom is None else w*np.asarray(denom)
    terms=w*v
    mu,se=ratio_se(terms,d,block)
    blocks=group_sum(np.column_stack([terms,d]),block)
    loo=blocks.sum(axis=0)-blocks
    metrics=dict(n=len(w),blocks=len(blocks),effective=w.sum()**2/(w@w),mean=mu,se=se,
                 snr=mu/se,loo_min=(loo[:,0]/loo[:,1]).min(),loo_max=(loo[:,0]/loo[:,1]).max())
    if draws:
        b=block_draws(blocks,draws=draws,seed=9005,sign=False)
        lo,hi=np.quantile(b[:,0]/b[:,1],[.025,.975])
        metrics.update(low=lo,high=hi)
    return metrics
