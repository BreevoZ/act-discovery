"""Z51a. Paired uncertainty across components and radio samples for the same region draw."""
import numpy as np
import pandas as pd
from . import microwave_registration as r

st,a=r.st,r.a


def align(d):
    arrays=[st.spatial(d,st.include(d['group'],k)) for k in ['B_miss','B_hit']]
    code=np.unique(np.concatenate([v[0] for v in arrays]))
    w=np.zeros((len(code),2,2))
    y=np.zeros((len(code),2,2,len(a.SHIFTS),len(a.m.MAPS)))
    for i,(x,n,t) in enumerate(arrays):
        idx=np.searchsorted(code,x)
        w[idx,i]=n
        y[idx,i]=t[:,:,1]
    return w,y


def joint(w,y,seed=342110):
    rng=np.random.default_rng(seed)
    n=len(w)
    def mean(u,t):
        if (u<=0.).any():
            raise ArithmeticError('zero support')
        return (t/u[...,None,None]).mean(axis=-3)
    value=mean(w.sum(axis=0),y.sum(axis=0))
    v=[value[None]]
    for step in range(0,st.NBOOT,400):
        b=rng.multinomial(n,np.full(n,1./n),size=min(st.NBOOT-step,400))
        def draw(z):
            return (b@z.reshape(n,-1)).reshape((len(b),*z.shape[1:]))
        v.append(mean(draw(w),draw(y)))
    return np.concatenate(v)


def summary(z,positive=False):
    x=z[0]
    v=z[1:]
    out=dict(valid=np.isfinite(v).sum())
    if np.isfinite(x):
        out['point']=x
    if np.isfinite(x) and out['valid']>=.95*len(v):
        good=v[np.isfinite(v)]
        lo,hi=np.percentile(good,[2.5,97.5])
        out.update(se=good.std(ddof=1),lo95=lo,hi95=hi)
        if positive and len(good)==len(v):
            out.update(p=(1.+np.count_nonzero(abs(good-x)>=abs(x)))/(len(v)+1.))
    return out


def profiles(tag,d):
    w,y=align(d)
    values=joint(w,y)
    t=values[:,0,:,r.T]
    _,ref=st.roots(t)
    if not np.isfinite(ref).all():
        raise ArithmeticError('weak reference crossing')
    np.testing.assert_allclose(st.interpolate(t,ref),0.,atol=1.e-11)
    rows=[]
    for i,key in enumerate(['B_miss','B_hit']):
        for j,name in enumerate(a.m.MAPS):
            dest=values[:,i,:,j]
            n,x=st.roots(dest)
            delta=st.interpolate(dest,ref)
            test=(key=='B_miss' and j!=r.T) or (key=='B_hit' and j==r.T)
            item=dict(tag=tag,area=key,map=name,ref=ref[0],zeros=n[0],draws=len(x)-1,
                   missing=(n[1:]==0).sum(),multiple=(n[1:]>1).sum())
            for label,v in [('root',x),('change',x-ref),('residual',delta)]:
                rec=summary(v,positive=test and label=='residual')
                item.update({label+'_'+k:u for k,u in rec.items()})
            rows.append(item)
    return rows


def run():
    out=[]
    for tag in a.q.r.rp.TAGS:
        out.extend(profiles(tag,a.collect(tag)))
    tested=[row for row in out if 'residual_p' in row]
    if len(tested)!=8:
        raise ValueError('cross-map comparisons')
    for row,p in zip(tested,a.s.rs.holm([q['residual_p'] for q in tested])):
        row['residual_holm']=p
    a.h.write('shift_cross',out)
    print(pd.DataFrame(tested)[['tag','area','map','root_point','root_valid','change_point','change_se',
         'residual_point','residual_se','residual_p','residual_holm']].to_string(index=False))


if __name__=='__main__':
    run()
