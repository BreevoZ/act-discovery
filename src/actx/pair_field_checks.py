"""Z31b. Exact resampling of trace ratios and paired spectral and contribution checks."""
import numpy as np
import pandas as pd
from . import pair_field_stats as s
from .inference import group_sum,holm
from .compact import write_csv
from .ratios import fieller

p,m,al,a,ms=s.p,s.m,s.al,s.a,s.ms
FIELDS=p.FIELDS
FILES=['resampling','spectral','fractions']
SPECS=[('y4','cib4'),('triple','y4'),('B','T'),('T',None)]
DRAWS=9999
SEED=718033
NAMES=['near','far','near_minus_far']
FACTORS=np.array([[1.,0.],[0.,1.],[1.,-1.]])


def trace(x):
    return np.sum(x*al.TRACE,axis=(-2,-1))


def paired(data):
    w,y,t,x=m.product(*data)
    raw=np.einsum('gwkifhj,ij->gwfh',x,al.TRACE)
    return w,y,t[:,:,0],raw


def mix(weights,group):
    return (weights@group.reshape(len(group),-1)).reshape((len(weights),)+group.shape[1:])


def resample(weights,parts):
    """Resample entire regional tuples. Include the random field mean in each ratio."""
    if weights.ndim!=2 or not np.isfinite(weights).all() or weights.min()<0.:
        raise ValueError('resampling weights')
    w,y,t,x=[mix(weights,v) for v in parts]
    if (w<=0.).any():
        raise ValueError('empty resample')
    raw=x/w[:,None,None,None]
    center=np.einsum('gwi,ij,gfhj->gwfh',t,al.TRACE,y,optimize=True)/w[:,None,None,None]**2
    return np.einsum('bw,gwfh->gbfh',FACTORS,raw-center)


def stress(parts,score):
    """Choose extremes after the fact. Hold everything else fixed and recompute."""
    hits=[]
    for order in [-1.,1.]:
        identity=np.argsort(order*score,axis=0)[:5].reshape(5,-1)
        n=identity.shape[1]
        kept=np.ones((n,len(score)))
        kept[np.arange(n),identity]=0.
        vals=resample(kept,parts).reshape(n,n)
        hits.append(np.diag(vals).reshape(score.shape[1:]))
    return hits


def distribution(z):
    use=s.keep(z,'main')
    block=z['block'][use]
    data=s.get(z,'main',use)
    parts=paired(data)
    est=m.fit(data)
    mean,score,left=[np.stack([trace(s.mode(est,key)[k]) for key in NAMES],axis=int(k>0))
                for k in range(3)]
    expected=resample(np.ones((1,len(block))),parts)
    np.testing.assert_allclose(expected[0],mean,atol=2.e-12)
    low,high=stress(parts,score)
    for geo,(width,offset) in enumerate(a.GEO):
        cells=a.merge_blocks(block,width,offset)
        compact=[group_sum(v,cells) for v in parts]
        g=len(compact[0])
        se=ms.grouped(group_sum(score,cells))
        loo=resample(1.-np.eye(g),compact)
        if width==6:
            np.testing.assert_allclose(loo,left,atol=1.e-11)
        jack=np.sqrt((g-1.)/g)*np.linalg.norm(loo-loo.mean(axis=0),axis=0)
        rng=np.random.default_rng([SEED,geo])
        vals=[]
        for idx in range(0,DRAWS,512):
            counts=rng.multinomial(g,np.full(g,1./g),size=min(512,DRAWS-idx))
            vals.append(resample(counts,compact))
        vals=np.concatenate(vals)
        sd=vals.std(axis=0,ddof=1)
        lo,hi=np.quantile(vals,[.025,.975],axis=0)
        for index in np.ndindex(mean.shape):
            h,j,k=index
            drops=loo[(slice(None),)+index]
            yield dict(window=NAMES[h],filter=p.FILTERS[j],field=FIELDS[k],width=width,
                 offset=offset,groups=g,value=mean[index],se=se[index],jackknife=jack[index],
                 minimum=drops.min(),maximum=drops.max(),draws=DRAWS,seed=SEED,
                 boot_se=sd[index],left=lo[index],right=hi[index],drop_five_high=low[index],
                 drop_five_low=high[index])


def covariance(x,y):
    a=np.column_stack([x,y])
    return (a.T@a)*len(a)/(len(a)-1.)


def correlation(x,y):
    norm=np.linalg.norm(x)*np.linalg.norm(y)
    return x@y/norm if norm>0. else np.nan


def redshift(z):
    for key in ['main','low','high','strict','select5','mask5','deep']:
        sel=s.keep(z,key)
        yield key,z['block'][sel],m.fit(s.get(z,key,sel))
    both=s.keep(z,'low')&s.keep(z,'high')
    yield 'change',z['block'][both],m.contrast(m.fit(s.get(z,'high',both)),m.fit(s.get(z,'low',both)))


def spectral(z):
    for case,block,fit in redshift(z):
        for key in NAMES:
            b,u,loo=s.mode(fit,key)
            for width,offset in a.GEO:
                grouped=group_sum(u,a.merge_blocks(block,width,offset))
                g=len(grouped)
                for h,filt in enumerate(p.FILTERS):
                    for f1,f2 in SPECS:
                        i=FIELDS.index(f1)
                        j=FIELDS.index(f2) if f2 else None
                        v=b[h,i]-(b[h,j] if f2 else 0.)
                        err=grouped[:,h,i]-(grouped[:,h,j] if f2 else 0.)
                        delete=loo[:,h,i]-(loo[:,h,j] if f2 else 0.)
                        name=f1+'_minus_'+f2 if f2 else f1
                        y=trace(err)
                        r=correlation(trace(grouped[:,h,i]),trace(grouped[:,h,j])) if f2 else np.nan
                        yield dict(case=case,window=key,filter=filt,contrast=name,width=width,offset=offset,
                           groups=g,corr=r,corr_T=correlation(y,trace(grouped[:,h,FIELDS.index('T')])),
                           corr_y=correlation(y,trace(grouped[:,h,FIELDS.index('y4')])),
                           **ms.measure(v,err,delete,'trace'))


def ratios(z):
    use=s.keep(z,'main')
    block=z['block'][use]
    raw=s.get(z,'main',use)
    real=m.fit(raw,m.D_ALL)
    random=m.fit(raw,m.R_ALL)
    full=m.fit(s.get(z,'main',use,True))
    groups=s.keep(z,'mask5')&s.keep(z,'select5')
    after=m.fit(s.get(z,'mask5',groups))
    before=m.fit(s.get(z,'select5',groups))
    entries=[('ordinary',block,s.mode(random,'near'),s.mode(real,'near')),
             ('inner',block,s.mode(full,'r0_12'),s.mode(full,'near'))]
    for key in ['near','near_minus_far']:
        den=s.mode(before,key)
        entries.append(('mask_loss_'+key,z['block'][groups],m.contrast(den,s.mode(after,key)),den))
    for label,regions,num,den in entries:
        for width,offset in a.GEO:
            cells=a.merge_blocks(regions,width,offset)
            x,y=[trace(t[0]) for t in (num,den)]
            sx,sy=[group_sum(trace(t[1]),cells) for t in (num,den)]
            g=len(sx)
            for h,filt in enumerate(p.FILTERS):
                for field in s.Y+['triple','matched']:
                    k=FIELDS.index(field)
                    cov=covariance(sx[:,h,k],sy[:,h,k])
                    u,v=x[h,k],y[h,k]
                    tag,left,right=fieller(u,v,cov,g)
                    yield dict(ratio=label,filter=filt,field=field,width=width,offset=offset,
                        groups=g,numerator=u,denominator=v,num_se=np.sqrt(cov[0,0]),
                        den_se=np.sqrt(cov[1,1]),cov=cov[0,1],fraction=u/v if v else np.nan,
                        set95=tag,left=left,right=right)


def run():
    z=p.collect(read_only=True)
    frames=[pd.DataFrame(fn(z)) for fn in [distribution,spectral,ratios]]
    t=frames[1]
    sel=t['case'].isin(['main','low','high','change'])&t.window.eq('near_minus_far')&t['filter'].eq('broad')
    groups=t[sel].groupby(['width','offset'])
    if len(groups)!=len(a.GEO) or (groups.size()!=16).any():
        raise ArithmeticError('diagnostic group size')
    t.loc[sel,'adjusted']=groups.two.transform(holm)
    print(t[sel&(t.width==6)][['case','contrast','value','se','corr_T','adjusted']].to_string(index=False))
    for key,rows in zip(FILES,frames):
        write_csv(p.c.OUT/f'pair_field_{key}.csv',rows)


if __name__=='__main__':
    run()
