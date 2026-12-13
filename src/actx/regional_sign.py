"""Z16d. Invert independent regional score signs for a linearized ratio."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cmass_moments as cm
from .compact import write_csv
from .disjoint_data import OUT

SEED=417923
DRAWS=262143


def interval(center,z,b):
    """For one sign draw z=a'g, b=a'w, find t with |z+(r-t)b|>=|r-t|."""
    b=np.asarray(b)
    z=np.asarray(z)
    if b.shape!=z.shape or np.any(abs(b)>1.+1.e-12):
        raise ValueError('fractional exposure')
    edge=abs(b)>=1.-1.e-14
    d=np.where(edge,0.,b)
    x=center-z/(1.-d)
    y=center+z/(1.+d)
    lo=np.minimum(x,y)
    hi=np.maximum(x,y)
    same=b*z
    low=np.where(edge,np.where(same<-1.e-14,center+.5*same,-np.inf),lo)
    high=np.where(edge,np.where(same>1.e-14,center+.5*same,np.inf),hi)
    return low,high


def flips(n,draws,seed,exact,batch=2048):
    total=(1<<n) if exact else draws
    rng=np.random.default_rng(seed)
    for start in range(0,total,batch):
        k=min(batch,total-start)
        if exact:
            t=np.arange(start,start+k)[:,None]
            a=(t>>np.arange(n))&1
        else:
            a=rng.integers(0,2,(k,n),dtype=np.int8)
        yield 2.*a-1.


def invert(r,g,w,draws=DRAWS,seed=SEED,alpha=.05):
    n=len(w)
    if (n<3 or g.shape!=w.shape or w.ndim!=1 or np.any(w<0.) or abs(g.sum())>1.e-9 or
        abs(w.sum()-1.)>1.e-9 or not 0.<alpha<.5 or draws<10 or not np.isfinite(g+w+r).all()):
        raise ValueError('data')
    exact=n<=17
    vals=np.column_stack([g,w])
    res=np.concatenate([a@vals for a in flips(n,draws,seed,exact)])
    z,b=res.T
    lo,hi=interval(r,z,b)
    k=int(np.floor((len(res)+int(not exact))*alpha))
    left=np.partition(lo,k-1)[k-1] if k else -np.inf
    right=np.partition(hi,-k)[-k] if k else np.inf
    val=z+r*b
    tol=1.e-12*abs(r)+2.e-14
    def tail(a):
        return (a.sum()+int(not exact))/(len(a)+int(not exact))
    p=tail(abs(val)>=abs(r)-tol)
    p1=tail(val>=r-tol)
    if not left<=r<=right:
        raise ValueError('inversion')
    return dict(sign_p=p,positive_p=p1,sign_low=left,sign_high=right,exact=int(exact),
                trials=len(res),seed=seed)


def stats(r,g,w):
    n=len(w)
    se=np.linalg.norm(g)*np.sqrt(n/(n-1.))
    t=r/se
    h=g+r*w
    crit=student.ppf(.975,n-1)
    return dict(n=n,estimate=r,se=se,t=t,p=2.*student.sf(abs(t),n-1),
                t_low=r-crit*se,t_high=r+crit*se,eff_weight=1./(w@w),
                peak=w.max(),null_z=r/np.linalg.norm(h),peak_null=np.max(h*h)/(h@h),
                eff_null=(h@h)**2/np.sum(h**4),**invert(r,g,w))


def input_frames():
    a=pd.read_csv(OUT/'local_pair_regions.csv').query("partition=='main'").assign(tag='high',place='act')
    b=pd.read_csv(OUT/'pair_transfer_regions.csv')
    x=pd.read_csv(OUT/'local_pair_values.csv').assign(tag='high',place='act')
    y=pd.read_csv(OUT/'pair_transfer_values.csv')
    rows=pd.concat([a,b],ignore_index=True)
    values=pd.concat([x,y],ignore_index=True)
    return rows,values[(values.reference=='survey')&(values.partition=='main')&(values.kind=='local')]


def run():
    rows,values=input_frames()
    records=[]
    detail=[]
    for (tag,place,band),a in rows.groupby(['tag','place','band']):
        a=a.sort_values('block')
        rank=a.W.rank(ascending=False,method='first').to_numpy()
        for field in (['res_sign','res_pressure'] if place=='act' else ['res_sign']):
            v=values[(values.tag==tag)&(values.place==place)&(values.band==band)&
                     (values.quantity==field)]
            r=v.value.item()
            w=a.W.to_numpy()/a.W.sum()
            g=a['score_'+field].values.copy()
            if abs(g.sum())>1.e-9:
                raise ValueError('rounded input error')
            g-=g.sum()*w
            meta=dict(tag=tag,place=place,band=band,quantity=field)
            h=g+r*w
            detail.extend(dict(**meta,block=m,rank=k,weight=f,score=s,null_score=t,null_share=t*t/(h@h))
                         for m,k,f,s,t in zip(a.block,rank,w,g,h))
            for size,offset in cm.GEO:
                group=cm.merge_blocks(a.block.values,size,offset)
                i=np.unique(group,return_inverse=True)[1]
                scores=np.bincount(i,weights=g)
                exposure=np.bincount(i,weights=w)
                obj=stats(r,scores,exposure)
                if size==6.:
                    np.testing.assert_allclose(obj['se'],v.se.item(),atol=1.e-11)
                records.append(dict(**meta,width=size,offset=offset,**obj))
    result=pd.DataFrame(records)
    print(result[(result.width==6.)&(result.band=='near')][
        ['tag','place','quantity','estimate','t','null_z','sign_p','positive_p','sign_low','sign_high',
         'eff_weight']].to_string(index=False))
    write_csv(OUT/'regional_sign.csv',result)
    write_csv(OUT/'regional_leverage.csv',pd.DataFrame(detail))


if __name__=='__main__':
    run()
