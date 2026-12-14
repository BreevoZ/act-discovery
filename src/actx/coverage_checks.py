"""Z38. Paired block deletions, bootstrap retracing selection corrections and hot cells."""
import numpy as np
from . import coverage_stats as s
from .inference import group_sum

v,e,g=s.v,s.e,s.g
DRAWS=4999
SEED=599713
DESCRIPTIVE=['main','strict','change','mix_compose',s.LOCAL,'share_S']


def targets(area):
    labels=[(d,k) for key,d,k in s.TESTS if key==area]
    fields=['y4','cib4','matched','act_near','act_clear','other','excess12']
    if area=='west':
        fields+=['xmatch','xother','x_near','x_clear']
    for name in DESCRIPTIVE:
        labels.extend((name,key) for key in fields if (name,key) not in labels)
    return labels


def assemble(area):
    labels=targets(area)
    designs=np.array([v.NAMES.index(d) for d,k in labels])
    fields=np.array([v.FIELDS.index(k) for d,k in labels])
    def pick(y):
        return y[...,designs,2,fields]
    def fit(data,w):
        return pick(v.contrast(v.fits(data,w)))
    return labels,pick,fit


def delete(score,fit,data):
    # One distinct five-cell stress deletion for each target.
    result=[]
    for sign in (1.,-1.):
        idx=np.argsort(sign*score,axis=0)[:5].T
        keep=np.ones((idx.shape[0],len(score)))
        keep[np.arange(len(keep))[:,None],idx]=0.
        result.append(np.diag(fit(data,keep)))
    return result


def sample(block,raw,area):
    data=v.parts(raw)
    labels,pick,fit=assemble(area)
    point,u=[pick(v.contrast(y)) for y in v.estimate(data)]
    for j,(width,offset) in enumerate(s.a.GEO):
        cells=s.a.merge_blocks(block,width,offset)
        compact=v.merge(data,cells)
        score=group_sum(u,cells)
        n=len(score)
        np.testing.assert_allclose(fit(compact,np.ones((1,n)))[0],point,atol=2.e-12)
        leave=fit(compact,1.-np.eye(n))
        jack=np.sqrt((n-1.)/n)*np.linalg.norm(leave-leave.mean(axis=0),axis=0)
        lo,hi=delete(score,fit,compact) if n>6 else (np.full_like(point,np.nan),)*2
        sd=s.scale(score)
        rng=np.random.default_rng([SEED,j])
        pieces=[]
        for start in range(0,DRAWS,192):
            mult=rng.multinomial(n,np.ones(n)/n,size=min(192,DRAWS-start))
            pieces.append(fit(compact,mult))
        y=np.concatenate(pieces)
        low,median,high=np.quantile(y,[.025,.5,.975],axis=0)
        se=y.std(axis=0,ddof=1)
        for i,(name,key) in enumerate(labels):
            z=score[:,i]
            desc=dict(area=area,design=name,field=key,width=width,offset=offset,groups=n)
            yield 'bootstrap',dict(**desc,value=point[i],se=sd[i],jackknife=jack[i],
               minimum=leave[:,i].min(),maximum=leave[:,i].max(),seed=SEED,draws=len(y),
               boot_se=se[i],left=low[i],middle=median[i],right=high[i],drop_low=lo[i],
               drop_high=hi[i],peak=max(abs(z))/sd[i] if sd[i]>0. else np.nan)
            if (area,name,key) in s.TESTS and j in (0,7,8):
                for h,b in enumerate(np.unique(cells)):
                    yield 'influence',dict(**desc,cell=b,score=z[h],loo=leave[h,i])


def retention(block,raw,area):
    """D versus R retention differences. No survey-weight correction beyond the Z31 factors."""
    q=raw['norm']
    rates=np.stack([q[...,0],.5*(q[...,1]+q[...,2])],axis=-1)
    num=rates.sum(axis=0)
    den=num[0]
    proportion=num/den
    delta=(rates-rates[:,:1]*proportion)/den
    for j,name in enumerate(g.DESIGNS):
        if j==0:
            continue
        diff=proportion[j,0]-proportion[j,1]
        impact=delta[:,j,0]-delta[:,j,1]
        for width,offset in s.a.GEO:
            u=group_sum(impact,s.a.merge_blocks(block,width,offset))
            yield dict(area=area,design=name,width=width,offset=offset,groups=len(u),
                real=proportion[j,0],random=proportion[j,1],**s.inference(diff,u))


def run():
    z,_=e.collect(read_only=True)
    tables=dict(bootstrap=[],influence=[],retention=[])
    for area in e.AREAS:
        b,raw=v.select(z,area)
        for label,row in sample(b,raw,area):
            tables[label].append(row)
            if label=='bootstrap' and (area,row['design'],row['field']) in s.TESTS:
                if row['width'] in (6.,36.):
                    print('coverage',area,row['design'],row['field'],row['width'],row['offset'],
                       row['boot_se'],row['left'],row['right'],flush=True)
        tables['retention'].extend(retention(b,raw,area))
    s.finish(tables)


if __name__=='__main__':
    run()
