"""Z11. Partial response and independent-footprint predictive gain."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from . import coherence_data as cd
from .compact import write_csv
from .inference import holm

c,cm,OUT=cd.c,cd.cm,cd.OUT
PRIMARY=[('act','mv_low'),('external','mv_low'),('gas','y4_10')]
CONTROL=[('act','curl_low'),('act','diff_low'),('external','mv_mf'),('gas','tsznull_10')]
SIGNS=65535


@dataclass
class View:
    block: np.ndarray
    n: np.ndarray
    scatter: np.ndarray

    def weights(self,w):
        return View(self.block,self.n*w,self.scatter*w[:,None,None])


def select(t,place,name,level='full',score='near',cut='all'):
    """A scatter of the nuisance terms followed by S and an outcome."""
    names=c.NAMES+cd.fields(place)
    xi=[names.index(k) for k in c.LEVELS[level]+[score]]
    transform={name:1.} if isinstance(name,str) else name
    yi=[names.index(k) for k in transform]
    j=xi+yi
    key='small' if cut=='small' else 'scatter'
    n=t['small_n'] if cut=='small' else t['n']
    mask=(n>0)&(t['cover']>=(60. if cut=='tight' else 30.))
    a=t[key][mask][:,j][:,:,j]
    if not isinstance(name,str):
        h=np.eye(len(j))[:,:len(xi)+1]
        h[len(xi):,-1]=list(transform.values())
        a=h.T@a@h
    return View(t['block'][mask],n[mask].astype(float),a)


def residuals(g):
    """Two residual coefficient vectors for S and K after projection on W."""
    p=g.shape[-1]-2
    e=np.broadcast_to(np.eye(2,dtype=g.dtype),g.shape[:-2]+(2,2))
    if not p:
        return e
    scale=np.sqrt(np.diagonal(g[...,:p,:p],axis1=-2,axis2=-1))
    h=g[...,:p,:p]/scale[...,None,:]/scale[..., :,None]
    r=g[...,:p,p:]/scale[..., :,None]
    fit=np.linalg.solve(h,r)/scale[..., :,None]
    return np.concatenate([-fit,e],axis=-2)


def parameters(g,n):
    v=residuals(g)
    a=v.swapaxes(-1,-2)@g@v
    rr=a[...,0,0]
    b=a[...,0,1]/rr
    rms=np.sqrt(rr/n)
    return np.stack([b,rms,b*rms,a[...,0,1]/np.sqrt(rr*a[...,1,1]),
                     rr/g[...,-2,-2]],axis=-1)


def condition(g):
    probe=g[:-1,:-1]
    scale=np.sqrt(np.diag(probe))
    h=probe/scale[:,None]/scale[None,:]
    if not np.isfinite(h).all() or np.linalg.eigvalsh(h).min()<=1.e-8:
        raise ValueError('dependent predictors')
    return np.linalg.cond(h)


def estimate(t):
    g=t.scatter.sum(axis=0)
    condition(g)
    n=t.n.sum()
    value=parameters(g,n)
    step=1.e-20
    score=parameters(g+step*1j*t.scatter,n+step*1j*t.n).imag/step
    deleted=parameters(g-t.scatter,n-t.n)
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=3.e-9)
    if not np.isfinite(deleted).all():
        raise ValueError('degenerate leave-one fit')
    m=t.n>0
    return cm.Estimate(t.block,m,m,['slope','residual_rms','one_rms','partial_r','remaining'],
                       value,score,deleted)


def null_scores(t):
    """Regional products of residuals under the hypothesis of a zero coefficient."""
    v=residuals(t.scatter.sum(axis=0))
    a=v.T@t.scatter@v
    return a[:,0,1]


def sign_check(t,seed=196381,draws=SIGNS):
    z=null_scores(t)
    r=np.random.default_rng(seed)
    count=0
    for start in range(0,draws,1024):
        f=r.integers(0,2,(min(draws-start,1024),len(z)),dtype=np.int8)
        count+=np.sum(np.abs((2*f-1)@z)>=abs(z.sum())*(1.-1.e-12))
    return (1.+count)/(1.+draws)


def coefs(g):
    """Nested models, S added last. Return the two residuals on the same columns."""
    a=residuals(g)
    m=a.swapaxes(-2,-1)@g@a
    b=m[...,0,1]/m[...,0,0]
    full=a[...,1]-b[...,None]*a[...,0]
    return np.stack([a[...,1],full],axis=-1)


def prediction(train,test):
    """Fractional reduction in held-out squared error for two training-sky fits."""
    a=coefs(train)
    loss=a.swapaxes(-2,-1)@test@a
    base=loss[...,0,0]
    gain=base-loss[...,1,1]
    var=base+loss[...,1,1]-2.*loss[...,0,1]
    return np.stack([gain/base,gain/test[...,-1,-1],(base-loss[...,0,1])/var],axis=-1)


def transfer(train,test):
    blocks=np.union1d(train.block,test.block)
    def expand(t):
        m=np.zeros((len(blocks),)+t.scatter.shape[1:])
        m[np.searchsorted(blocks,t.block)]=t.scatter
        return m,m.sum(axis=0)
    u,a=expand(train)
    v,b=expand(test)
    condition(a)
    condition(b)
    value=prediction(a,b)
    deleted=prediction(a-u,b-v)
    score=prediction(a+1j*1.e-20*u,b+1j*1.e-20*v).imag/1.e-20
    if not np.isfinite(score).all() or not np.isfinite(deleted).all():
        raise ValueError('prediction check')
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=1.e-6)
    return cm.Estimate(blocks,np.isin(blocks,train.block),np.isin(blocks,test.block),
                       ['relative','variance_fraction','incremental_slope'],value,score,deleted)


def measures(t,place,label,kind,transform=None,level='full',score='near',cut='all'):
    v=select(t,place,label if transform is None else transform,level,score,cut)
    e=estimate(v)
    keys=dict(footprint=place,field=label,level=level,score=score,cut=cut,n=int(v.n.sum()),
              family=kind,cond=condition(v.scatter.sum(axis=0)))
    return v,e,keys


def rows(tables):
    cases=PRIMARY+CONTROL
    for p,k in cases:
        yield measures(tables[p],p,k,'primary' if (p,k) in PRIMARY else 'null')
    for p in cd.PLACES:
        t=tables[p]
        for name in cd.fields(p):
            if (p,name) not in cases:
                yield measures(t,p,name,'other')
        if p in cd.rl.FOOT:
            for name in cd.fields(p):
                if not name.endswith('_ctrl'):
                    yield measures(t,p,name+'_pair','other',{name:1.,name+'_ctrl':-1.})
        else:
            for name in ['cib4','triple']:
                for r in (10,6,3):
                    yield measures(t,p,f'y4_minus_{name}_{r}','other',{f'y4_{r}':1.,f'{name}_{r}':-1.})
        main='mv_low' if p in cd.rl.FOOT else 'y4_10'
        for level in list(c.LEVELS)[:-1]:
            yield measures(t,p,main,'adjustment',level=level)
        for s in c.SCORE[1:]:
            yield measures(t,p,main,'window',score=s)
        for cut in ['small','tight']:
            yield measures(t,p,main,'support',cut=cut)


def report(tables):
    r,geo,reg,forecasts=[],[],[],[]
    main={}
    for v,e,keys in rows(tables):
        flag=keys['family'] in ('primary','null')
        if flag:
            keys['sign_p']=sign_check(v)
            geo.extend(cm.describe(e.subset(['slope']),keys,True))
            s=null_scores(v)
            for i,b in enumerate(v.block):
                reg.append(dict(footprint=keys['footprint'],field=keys['field'],block=b,
                          n=int(v.n[i]),partial_product=s[i],influence=e.score[i,0],
                          deleted=e.deleted[i,0]))
            if keys['family']=='primary':
                main[keys['footprint']]=v
        r.extend(cm.describe(e,keys))
    tab=pd.DataFrame(r)
    for kind,n in [('primary',3),('null',4)]:
        m=(tab.family==kind)&(tab.quantity=='slope')
        if m.sum()!=n or not np.isfinite(tab.loc[m,'p']).all():
            raise ValueError('test family')
        tab.loc[m,'adjusted']=holm(tab.loc[m,'p'].values)
    for target,train in cm.OTHER.items():
        cal=transfer(main[train],main[target])
        forecasts.extend(cm.describe(cal,dict(train=train,test=target),True))
    for name,frame in [('values',tab),('geography',geo),('regions',reg),('transfer',forecasts)]:
        write_csv(OUT/f'coherence_{name}.csv',pd.DataFrame(frame))
    print(tab.loc[tab.adjusted.notna(),['footprint','field','family','value','se','t',
                        'p','adjusted','sign_p','jack_se']].to_string(index=False))
    print(pd.DataFrame(forecasts).query('width==6').to_string(index=False))


if __name__=='__main__':
    inputs=cd.run()
    cd.audit(inputs)
    report(inputs)
