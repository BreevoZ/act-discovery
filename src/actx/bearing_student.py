"""Z40d. Conditional, studentized sign diagnostic for a small number of areas."""
import numpy as np
from scipy.stats import t as student
from . import bearing_sign as s
from .inference import group_sum

b,r=s.b,s.r
STEP=1.e-14


def apply_signs(reg,w):
    return tuple(y*w[(slice(None),)+(None,)*(y.ndim-1)] if k>=2 else y
                 for k,y in enumerate(reg))


def derivative(reg,meta):
    n=len(reg[0])
    w=1.+np.eye(n)*(STEP*1j)
    return s.flatten(meta,s.maps(reg,w,False)).imag/STEP


def basis(terms,labels,meta):
    # L[h,g,j] is the area g derivative for contrast j with only h's
    # angular residual nonzero. It carries the full fitted-mean derivative.
    n=len(np.unique(labels))
    l=np.zeros((n,n,len(meta)))
    err=0.
    for k,(idx,pos,reg) in enumerate(terms):
        q=tuple(group_sum(v,labels[pos]) for v in reg)
        subset=meta[idx]
        source=np.searchsorted(np.unique(labels),np.unique(labels[pos]))
        coeff=np.stack([derivative(apply_signs(q,x),subset) for x in np.eye(len(source))])
        w=np.random.default_rng(182+k).choice([-1.,1.],size=len(source))
        fit=derivative(apply_signs(q,w),subset)
        diff=np.einsum('h,hgj->gj',w,coeff)-fit
        err=max(err,abs(diff).max())
        l[np.ix_(source,source,idx)]=coeff
    if err>1.e-13:
        raise ArithmeticError('sign derivative')
    return l,err


def quadratic(l):
    n=len(l)
    i,j=np.triu_indices(n,1)
    diag=(l*l).sum(axis=(0,1))
    return diag,2.*(l[i]*l[j]).sum(axis=1),i,j


def statistic(w,raw,form,factor):
    d,off,i,j=form
    variance=d+(w[:,i]*w[:,j])@off
    if variance.min()<=0.:
        raise ArithmeticError('degenerate statistic')
    return (w@raw)/np.sqrt(variance*factor)


def check_grid(index,orig,support,meta,score,terms,raw,width,offset):
    labels=s.s.a.merge_blocks(orig,width,offset)
    cells=np.unique(labels)
    n=len(cells)
    by=np.array([len(np.unique(labels[use])) for use in support.T])
    ns=by[(meta.area=='west').values.astype(int)]
    u=group_sum(score,labels)
    keep=np.linalg.norm(u,axis=0)>1.e-14
    counts=ns[keep]
    factor=counts/(counts-1.)
    y=group_sum(raw,labels)[:,keep]
    z=meta.loc[keep]
    l,err=basis(terms,labels,meta)
    np.testing.assert_allclose(l.sum(axis=0),u,atol=1.e-13)
    l=l[:,:,keep]
    form=quadratic(l)
    t=z.value.values/np.sqrt((u[:,keep]**2).sum(axis=0)*factor)
    direct=statistic(np.ones((1,n)),y,form,factor)[0]
    np.testing.assert_allclose(t,direct,rtol=1.e-9,atol=2.e-10)
    w=np.random.default_rng(82490).choice([-1.,1.],size=(3,n))
    check=np.einsum('bh,hgj->bgj',w,l)
    target=(w@y)/np.sqrt((check**2).sum(axis=1)*factor)
    np.testing.assert_allclose(statistic(w,y,form,factor),target,rtol=1.e-9,atol=1.e-10)
    exact=n<=s.BASELINE
    maxima=[]
    power=[]
    eps=1.e-8
    marginal=np.zeros(len(t))
    for flip in s.signs(n,index):
        signed=statistic(flip,y,form,factor)
        marginal+=np.count_nonzero(abs(signed)>=abs(t)-eps,axis=0)
        maxima.append(abs(signed).max(axis=1))
        power.append((signed*signed).mean(axis=1))
    peak=np.concatenate(maxima)
    mse=np.concatenate(power)
    corr=int(not exact)
    total=len(peak)+corr
    p0=2.*student.sf(abs(t),counts-1)
    cut=np.quantile(peak,[.5,.95,.99])
    max_t=abs(t).max()
    tail=(corr+np.sum(peak>=max_t-eps))/total
    avg=(t*t).mean()
    checks=[('largest_t',np.argmax(abs(t))),('smallest_p',np.argmin(p0)),
            ('original_36',np.flatnonzero(z.index==909)[0])]
    for choice,k in checks:
        yield dict(width=width,offset=offset,choice=choice,key=z.index[k],groups=counts[k],
             total_groups=n,tests=len(t),seed=s.SEED,draws=len(peak),exact=exact,
             t=t[k],marginal=p0[k],signed=(marginal[k]+corr)/total,
             adjusted=(corr+np.sum(peak>=abs(t[k])-eps))/total,
             median_max=cut[0],q95_max=cut[1],q99_max=cut[2],mean_square=avg,
             mean95=np.quantile(mse,.95),mean_p=(corr+np.sum(mse>=avg-eps))/total,
             maximum=max_t,max_p=tail,derivative=err,t_error=abs(t-direct).max())


def run():
    z,prior=b.x.collect(read_only=True)
    orig,support,meta,score,_=r.gather(z,prior)
    terms,raw=s.build(z,prior,orig,meta)
    out=[]
    for j,(width,offset) in enumerate(s.s.a.GEO):
        if width<24:
            continue
        rows=list(check_grid(j,orig,support,meta,score,terms,raw,width,offset))
        out.extend(rows)
        print(width,offset,rows[0],flush=True)
    r.a.finish(dict(student=out))


if __name__=='__main__':
    run()
