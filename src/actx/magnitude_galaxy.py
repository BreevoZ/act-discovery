"""Z18d. Complete the matched weight space with within-bin galaxy residuals."""
import numpy as np
from . import magnitude_project as p


def support(q,h,width):
    """Two directions per contributing bin, at least two such bins per stratum."""
    mag=np.floor(abs(q)/width).astype(int)
    k=p.m.bins(p.m.bins(h)*(mag.max()+1)+mag)
    j=2*k+(q>0)
    count=np.bincount(j,minlength=2*(k.max()+1)).reshape(-1,2)
    both=count.min(axis=1)>0
    groups=np.unique(k,return_index=True)[1]
    n=np.bincount(p.m.bins(h)[groups],weights=both)
    return both[k]&(n[p.m.bins(h)]>=2),j


def transform(q,h,x,width=.2):
    c=p.design(q,h,width)
    use,j=support(q,h,width)
    projected=c.back(c.forward(x))
    if not use.any():
        return np.zeros_like(projected),use,0
    ix=p.m.bins(j[use])
    counts=np.bincount(ix)
    sums=np.zeros((len(counts),x.shape[1]))
    np.add.at(sums,ix,x[use])
    projected[use]+=x[use]-(sums/counts[:,None])[ix]
    projected[~use]=0.
    rank=len(c.root)-len(c.norm)+use.sum()-len(counts)
    return projected,use,rank


def expand(x,h):
    """Independent slopes in each stratum for every column of x."""
    g=p.m.bins(h)
    a=np.zeros((len(x),g.max()+1,x.shape[1]))
    a[np.arange(len(x)),g]=x
    return a.reshape(len(x),-1)


def optimal(q,h,z,survey,environment,width=.2):
    dz=z-z.mean()
    x=np.column_stack([q,abs(q),dz,dz*np.sign(q),p.signed(q,survey),p.signed(q,environment)])
    fx,use,free=transform(q,h,x,width)
    n=len(p.MODELS)
    out=np.zeros((len(q),n))
    ranks=np.zeros(n,int)
    if not use.any():
        return out,ranks,free,use
    a=fx[use]
    j=4+2*survey.shape[1]
    cols={'redshift':expand(a[:,2:4],h[use]),'trend':expand(a[:,1:4],h[use]),
          'survey':a[:,4:j],'environment':a[:,j:]}
    out[use,0]=a[:,0]
    for i,sets in enumerate(p.MODELS.values()):
        if sets:
            out[use,i],ranks[i]=p.residual(a[:,0],np.column_stack([cols[key] for key in sets]))
    exposure=(out*out).sum(axis=0)
    np.testing.assert_allclose(out.T@q,exposure,rtol=1.e-9,atol=1.e-8)
    np.testing.assert_allclose(out.T@out[:,0],exposure,rtol=1.e-9,atol=1.e-8)
    if np.any(ranks>free) or np.any(exposure[-1]>exposure+1.e-8*max(1.,exposure[0])):
        raise ArithmeticError('unnested galaxy information')
    return out,ranks,free,use
