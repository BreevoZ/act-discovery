"""Simultaneous intervals for profile contrasts under block sign invariance."""
from itertools import combinations
import numpy as np


def subsets(n,size,seed,chunk=8192):
    """All sign patterns if feasible, otherwise fresh independent fair signs."""
    exact=2**n<=size
    if size<2 or n<1 or chunk<1:
        raise ValueError('sample size')
    rng=np.random.default_rng(seed)
    count=2**n if exact else size-1
    for start in range(0,count,chunk):
        stop=min(count,start+chunk)
        if exact:
            yield ((np.arange(start,stop)[:,None]>>np.arange(n))&1).astype(bool)
        else:
            yield rng.integers(0,2,size=(stop-start,n),dtype=np.uint8).astype(bool)


def means(mass,total,size,seed):
    """Each row is the set flipped. Include identity once beyond random draws."""
    n=len(mass)
    if (total.ndim!=2 or mass.ndim!=1 or len(total)!=n or n<1 or np.any(mass<=0.)
        or not np.isfinite(mass).all() or not np.isfinite(total).all()):
        raise ValueError('counts or sums')
    h=np.column_stack([mass,total]).astype(float)
    out=np.zeros((min(2**n,size),total.shape[1]))
    k=0
    for draw in subsets(n,size,seed):
        x=draw.astype(float)@h
        j=x[:,0]>0.
        count=int(j.sum())
        out[k:k+count]=x[j,1:]/x[j,:1]
        k+=count
    return out[:k],len(out)-k


def limits(averages,empty,levels):
    """Equal-tailed inversion. Empty subsets tie at every hypothesized value."""
    size=len(averages)+empty
    if empty<1 or not len(averages) or min(levels)<=0. or max(levels)>=1.:
        raise ValueError('levels')
    i,j=np.triu_indices(averages.shape[1],1)
    ranks=np.floor(.5*np.array(levels)*size).astype(int)+1-empty
    lo=np.full((len(ranks),len(i)),-np.inf)
    hi=-lo
    keep=np.flatnonzero(ranks>0)
    kth=ranks[keep]-1
    if len(keep):
        for z,(a,b) in enumerate(zip(i,j,strict=True)):
            v=averages[:,b]-averages[:,a]
            upper=len(v)-1-kth
            v.partition(np.r_[kth,upper])
            lo[keep,z]=v[kth]
            hi[keep,z]=v[upper]
    return i,j,lo,hi,ranks


def features(n,i,j,rise,fall):
    """Upper triangle of outward increases and decreases or bounds thereon."""
    if n<3 or np.isnan(rise).any() or np.isnan(fall).any():
        raise ValueError('profile')
    f=np.full((n,n),np.nan)
    f[i,j]=rise
    f[j,i]=fall
    a,b,c=np.array(list(combinations(range(n),3))).T
    depth=np.minimum(f[b,a],f[b,c])
    peak=np.minimum(f[a,b],f[c,b])
    h=int(np.argmax(depth))
    l,r=np.argmax(rise),np.argmax(fall)
    distance=max(0.,min(rise[l],fall[r]))*.5
    return dict(rise=max(0.,rise[l]),fall=max(0.,fall[r]),distance=distance,
          depth=max(0.,depth[h]),peak=max(0.,peak.max()),
          rise_a=i[l],rise_b=j[l],fall_a=i[r],fall_b=j[r],
          left=a[h],dip=b[h],right=c[h])
