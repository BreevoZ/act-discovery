"""Z32. Conditional angular contributions, coherent shifts and coverage sensitivity."""
import numpy as np
from . import pair_spectrum as s

a,d=s.a,s.d
NAMES=['bands','angular','cut','shift','curve','regions']
FAR=d.FAR
T=s.T
CUTS={**{k:((s.ELL>=l)&(s.ELL<h)).astype(float)
             for k,(l,h) in s.RANGES.items()},**s.CUTOFF}


def estimate(terms,mass,tol=1.e-12):
    """Fixed optical centering. Re-estimate the overall denominator."""
    if mass.min()<=0.:
        raise ValueError('positive region mass required')
    x=terms.sum(axis=0)
    centered=terms-np.outer(mass/mass.sum(),np.atleast_1d(x)).reshape(terms.shape)
    np.testing.assert_allclose(centered.sum(axis=0),0.,atol=tol)
    return x,s.grouped(centered)


def cuts(ref,z,r,j):
    ok=ref.use[:,j]
    mass=ref.size[ok,j]
    meta=dict(case=ref.cases[j])
    model=s.model(r,j,z['window'])
    x=z['terms'][ok,:,j]
    for k,method in enumerate(d.METHODS):
        u=x[:,k]
        for field,vec in s.VECTORS.items():
            f=dict(**meta,method=method,field=field)
            y=np.einsum('gfdb,f->gdb',u,vec)
            total=y.sum(axis=(1,2))
            np.testing.assert_allclose(total,ref.target[ok,j]@vec,atol=5.e-9)
            mu,err=estimate(y.sum(axis=1),mass)
            for idx,ell in enumerate(s.ELL):
                yield 'angular',dict(**f,ell=ell,overflow=int(idx==s.NB),
                        value=mu[idx],se=err[idx])
            for key,cut in CUTS.items():
                val,se=estimate(y.sum(axis=1)@cut,mass)
                spec=model*cut[None,:s.NB,None,None]**2
                pred=s.project(spec.sum(axis=(0,1)),vec,vec)
                yield 'bands',dict(**f,band=key,value=val,se=se,predicted=np.sqrt(pred),
                         exact_se=s.grouped(ref.delta[ok,j]@vec))
            if field not in s.CHECKS:
                continue
            t=np.einsum('gfdb,f->gdb',u,T)
            g=s.gain(r.local[ok],vec)
            clean=y.copy()
            clean[:,:,:s.NB]-=g*t[:,:,:s.NB]
            v0=s.project(r.local[ok],vec,vec)-g*s.project(r.local[ok],vec,T)
            pred=z['window'][ok,j,:,:s.NB]*v0
            for name,cut in CUTS.items():
                a0,u0=estimate(y.sum(axis=1)@cut,mass)
                b,v=estimate(t.sum(axis=1)@cut,mass)
                q,sd=estimate(clean.sum(axis=1)@cut,mass)
                expected=(pred*cut[None,None,:s.NB]**2).sum()
                yield 'cut',dict(**f,band=name,raw=a0,raw_se=u0,t=b,t_se=v,
                         value=q,se=sd,stat=q/sd,removed=a0-q,predicted=np.sqrt(expected))


def covariance(u):
    """Axes region by field by shift. Compare coherent and independent region shifts."""
    a0=u-u.mean(axis=-1,keepdims=True)
    pooled=np.einsum('ift,ijt->fj',a0,a0)/(a0.shape[-1]-1)
    total=a0.sum(axis=0)
    return total@total.T/(a0.shape[-1]-1),pooled


def correlation(x):
    if x.ndim!=1 or len(x)<3:
        raise ValueError('shift sequence')
    return np.corrcoef(x[1:],x[:-1])[0,1]


def summarize(u,cover,shift,vec,g,tag):
    target=u[:,:,shift==0].sum(axis=0)[:,0]
    off=abs(shift)>=240
    if tag=='positive':
        off&=shift>0
    if tag=='negative':
        off&=shift<0
    q=u[:,:,off]
    fraction=cover.sum(axis=0)[off]/cover.sum(axis=0)[shift==0][0]
    if tag=='scaled':
        q=q/np.sqrt(fraction)
    coherent,pooled=covariance(q)
    raw=q.sum(axis=0).T@vec
    row=vec-g*T
    clean=q.sum(axis=0).T@row
    x,y=target@vec,target@row
    def rank(z,b):
        return np.mean(abs(z-z.mean())>=abs(b-z.mean()))
    return dict(n=len(q),shifts=len(raw),min_kept=fraction.min(),avg_kept=fraction.mean(),
                **s.summary(coherent,vec),
                **{'pooled_'+k:v for k,v in s.summary(pooled,vec).items()},
                value=x,mean=raw.mean(),lag=correlation(raw),tail=rank(raw,x),
                fixed=g,residual=y,res_mean=clean.mean(),res_sd=clean.std(ddof=1),
                res_lag=correlation(clean),res_tail=rank(clean,y))


def diagnostic(ref,z,r,j):
    ok=ref.use[:,j]
    meta=dict(case=ref.cases[j])
    model=s.model(r,j,z['window']).sum(axis=(0,1))
    approx=ref.target[ok,j]-ref.size[ok,j,None]/ref.total[j]*ref.value[j]
    for field,vec in s.VECTORS.items():
        g=s.gain(model,vec)
        u=ref.delta[ok,j]@vec
        y=approx@vec
        full=ref.delta[ok,j]@(vec-g*T)
        part=approx@(vec-g*T)
        yield 'regions',dict(**meta,field=field,exact=s.grouped(u),fixed=s.grouped(y),
                    change=s.grouped(y-u),res_exact=s.grouped(full),
                    res_fixed=s.grouped(part),res_change=s.grouped(part-full))
    for k,method in enumerate(d.METHODS):
        shifts=z['shifted'][ok,k,j]
        cover=z['cover'][ok,k,j]
        valid=cover/z['area'][ok,j,None]
        keep=valid[:,FAR].min(axis=1)>=.8
        if keep.sum()<10:
            raise ArithmeticError('sky coverage')
        norm=z['area'][ok,j].sum()
        for i,lag in enumerate(d.SHIFT):
            val=shifts[:,:,i].sum(axis=0)
            yield 'curve',dict(**meta,method=method,ra_arcmin=.5*lag,far=int(FAR[i]),
                  coverage=cover[:,i].sum()/norm,**{f:val@v for f,v in s.VECTORS.items()})
        for field in s.CHECKS:
            vec=s.VECTORS[field]
            g=s.gain(model,vec)
            for tag in ['all','scaled','positive','negative','stable']:
                sel=keep if tag=='stable' else slice(None)
                s0=summarize(shifts[sel],cover[sel],d.SHIFT,vec,g,tag)
                yield 'shift',dict(**meta,method=method,field=field,subset=tag,**s0)


def statistics(ref,z):
    r=s.prepare(s.cov.read(),ref.blocks,z['dec'],*s.MODELS['primary'])
    for j in range(len(ref.cases)):
        yield from cuts(ref,z,r,j)
        yield from diagnostic(ref,z,r,j)


if __name__=='__main__':
    ref,z=d.collect()
    t=s.save('pair_angle',NAMES,statistics(ref,z))
    print(t['shift'].query("field=='delta' & subset=='all'").to_string(index=False))
    print(t['cut'].query("field=='delta' & method=='fill'").to_string(index=False))
