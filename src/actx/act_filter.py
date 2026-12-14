"""Z117. Cross-fit scale-constrained ACT filters with per-source second moments."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from . import act_filter_native as a

s=a.sample.s
K=a.K
FOLDS=5
AREAS=['north','south']
NAMES=['ap12','ap21','ap24','match12','match21','match24','flat','free','s1','s2']
DEN=[1,1,1,0,1,2,1,1,1,1]
J=NAMES.index('match21')
P=1+K*K*8+3


def profile(c):
    """Return the two columns A and the scalar quadratic A.T C A."""
    if c.shape[-2:]!=(K,K) or not np.isfinite(c).all():
        raise ValueError('covariance shape')
    if not np.allclose(c,c.swapaxes(-1,-2),rtol=2.e-10,atol=1.e-11):
        raise ValueError('asymmetry')
    np.linalg.cholesky(c)
    base=np.broadcast_to(np.eye(2),c.shape[:-2]+(2,2))
    weights=np.concatenate([base,-np.linalg.solve(c[...,2:,2:],c[...,2:,:2])],axis=-2)
    quad=weights.swapaxes(-1,-2)@c@weights
    d=-quad[...,0,1]/quad[...,1,1]
    minimum=quad[...,0,0]+d*quad[...,0,1]
    if not np.all(minimum>0.) or not np.isfinite(weights).all():
        raise ArithmeticError('ill-conditioned moments')
    return weights,quad,d,minimum


@dataclass
class Data:
    ra: np.ndarray
    fit: np.ndarray
    test: np.ndarray
    x: np.ndarray
    d: np.ndarray
    train: np.ndarray
    held: np.ndarray

    def fold(self):
        return s.s.region(self.ra,18)%FOLDS


def panel(data,area,layer,case='main'):
    w,t,g,rec=data
    use=g.copy()
    which=0
    if case in ['clear6','clear10']:
        which=1 if case=='clear6' else 2
    clear=a.z.d.clear(t['flags'],which)
    use&=clear[:,1:]
    m=4 if case=='four' else 2
    valid=clear[:,0]&(use[:,:4].sum(axis=1)>=m)&(use[:,4:].sum(axis=1)>=m)
    if case=='cluster':
        valid&=(t['cluster']>=10.)&(t['xray']>=10.)
    elif case not in ['main','reverse','transfer','clear6','clear10','four']:
        raise ValueError('case')
    test=a.sample.sky(w,area)
    train=~test if case=='transfer' else test
    include=valid&(test|train)
    x=np.zeros((*g.shape,a.M))
    x[g]=rec['value'][:,layer]
    d=np.zeros((*g.shape,3))
    d[g]=rec['slope']
    fit=use.copy()
    fit[:,:4]=False
    score=use.copy()
    score[:,4:]=False
    if case=='reverse':
        fit,score=score,fit
    return Data(w.ra.values[include],fit[include],score[include],x[include],d[include],
                train[include],test[include])


def sufficient(v):
    """Pack sufficient sums for the two free columns evaluated at three local slopes."""
    n=len(v.ra)
    x=v.x[:,:,:K]
    weights=v.fit/v.fit.sum(axis=1,keepdims=True)
    train=(x.swapaxes(1,2)@(x*weights[:,:,None]))*v.train[:,None,None]
    weights=v.held[:,None]*v.test/v.test.sum(axis=1,keepdims=True)
    powers=np.concatenate([np.ones_like(v.d[:,:,:1]),v.d,v.d**2],axis=2)
    # Smooth-map contrasts can lose nine decimals when evaluated as moment
    # differences. Accumulate held-out sums in extended precision on WSL.
    x=x.astype(np.longdouble)
    powers=powers.astype(np.longdouble)
    y=(x[:,:,:,None]*x[:,:,None,:]).reshape(n,-1,K*K)
    test=(weights[:,:,None]*powers).swapaxes(1,2)@y
    disks=(weights[:,:,None]*v.x[:,:,K:]**2).sum(axis=1)
    packed=np.column_stack([v.held,train.reshape(n,-1),test.reshape(n,-1),disks])
    if packed.shape!=(n,P) or not np.isfinite(packed).all():
        raise ValueError('power statistics')
    return packed


def rowsum(tab,labels,n):
    """Grouped rows with known number of groups, including missing cells."""
    order=np.argsort(labels,kind='stable')
    ids,first=np.unique(labels[order],return_index=True)
    sums=np.zeros((n,tab.shape[1]),dtype=tab.dtype)
    sums[ids]=np.add.reduceat(tab[order],first,axis=0)
    return sums


def powers(q):
    """Fit all folds and deletions from aggregated rows. Keep test slots held out."""
    trials,g,p=q.shape
    assert g==FOLDS and p==P
    train=q[:,:,1:1+K*K].reshape(trials,g,K,K)
    c=(train.sum(axis=1,keepdims=True)-train).astype(float)
    weights,quad,d,m=profile(c)
    test=q[:,:,1+K*K:-3].reshape(trials,g,7,K,K)
    v=weights.swapaxes(-1,-2)[:,:,None]@test@weights[:,:,None]
    flat=v[:,:,0,0,0]
    fit=flat[:,:,None]+2.*v[:,:,1:4,0,1]+v[:,:,4:7,1,1]
    def fixed(slope):
        return flat+slope*(2.*v[:,:,0,0,1]+slope*v[:,:,0,1,1])
    power=np.concatenate([q[:,:,-3:],fit,np.stack([flat,fixed(d),fixed(-1.),fixed(-2.)],axis=2)],axis=2)
    if np.any(power<=0.) or not np.isfinite(power).all() or np.any(q[:,:,0]<1.):
        raise ArithmeticError('invalid held-out power')
    total=power.sum(axis=1)/q[:,:,0].sum(axis=1,keepdims=True)
    return total.astype(float),power.astype(float),weights,d


def ratios(p):
    return p/p[...,DEN]


def apply(x,d,weights,free):
    """Per-site signals in NAMES order, with the local aperture derivatives."""
    y=x[:,:,:K]@weights
    flat=y[:,:,:1]
    grow=y[:,:,1:2]
    return np.concatenate([x[:,:,K:],flat+grow*d,flat,flat+grow*free[:,None,None],
                           flat-grow,flat-2.*grow],axis=2)


def direct(v,basis,free):
    """Explicit control predictions and independent constrained solve."""
    fold=v.fold()
    fitted=apply(v.x,v.d,basis[fold],free[fold])
    hold=v.held
    by_source=(v.test[:,:,None]*fitted**2).sum(axis=1)/v.test.sum(axis=1,keepdims=True)
    assert np.all(by_source[hold]>=0.)
    coeff=[]
    for j in range(FOLDS):
        k=(fold!=j)&v.train
        u=v.fit[k]
        n=u.sum(axis=1)
        x=(v.x[k,:,:K]/np.sqrt(n[:,None,None]))[u]
        c=x.T@x/len(n)
        a,r,d,m=profile(c)
        np.testing.assert_allclose(a,basis[j],rtol=1.e-9,atol=1.e-10)
        np.testing.assert_allclose(d,free[j],rtol=1.e-9,atol=1.e-10)
        h=np.eye(K)[:,:2]
        b=np.linalg.solve(c,h)
        np.testing.assert_allclose(a,b@np.linalg.inv(h.T@b),rtol=1.e-9,atol=1.e-10)
        unc=np.linalg.solve(c,h[:,0])
        np.testing.assert_allclose(a[:,0]+d*a[:,1],unc/unc[0],atol=1.e-9)
        coeff.append(dict(fold=j,ntrain=k.sum(),ntest=(hold&(fold==j)).sum(),
           condition=np.linalg.cond(c),minimum=m,dstar=d,curvature=r[1,1],
           **{f'w{i}_{l}':a[i,l] for i in range(K) for l in range(2)}))
    return by_source[hold],fitted[hold],coeff


def estimate(v):
    tab=sufficient(v)
    fold=v.fold()
    q=rowsum(tab,fold,FOLDS)
    p,sub,weights,free=powers(q[None])
    raw,signals,coeff=direct(v,weights[0],free[0])
    np.testing.assert_allclose(raw.mean(axis=0),p[0],rtol=1.e-10,atol=1.e-10)
    np.testing.assert_allclose(rowsum(raw,fold[v.held],FOLDS),sub[0],rtol=1.e-10,atol=1.e-10)
    for j,info in enumerate(coeff):
        info.update({name:sub[0,j,l]/info['ntest'] for l,name in enumerate(NAMES)})
    return tab,fold,q,p[0],raw,signals,coeff


def deletions(tab,fold,q,region):
    ids,index=np.unique(region,return_inverse=True)
    blocks=rowsum(tab,FOLDS*index+fold,len(ids)*FOLDS).reshape(len(ids),FOLDS,-1)
    p,*_=powers(q[None]-blocks)
    return ids,blocks[:,:,0].sum(axis=1),np.log(ratios(p))


def tails(v,raw,signals):
    use=v.test[v.held]
    w=(use/use.sum(axis=1,keepdims=True))[use]/len(use)
    y=signals[use]
    mean=w@y
    amp=abs(y)
    out=[]
    for j,idx in enumerate(DEN):
        x=raw[:,j]
        u=raw[:,idx]
        order=np.argsort(amp[:,j])
        q=np.searchsorted(np.cumsum(w[order]),[.50,.95,.99,.999])
        v50,v95,v99,v999=amp[order[q],j]
        a=np.maximum(x/x.mean(),u/u.mean())
        trim=np.argsort(a)[:int(.99*len(a))]
        out.append(dict(mean=mean[j],median=v50,p95=v95,p99=v99,p999=v999,
           max_share=x.max()/x.sum(),top10_share=np.sort(x)[-10:].sum()/x.sum(),
           trimmed=x[trim].sum()/u[trim].sum(),trim_n=len(trim)))
    return out


def analyze(data,area,layer,case):
    v=panel(data,area,layer,case)
    tab,fold,q,p,raw,signals,coeff=estimate(v)
    info=dict(area=area,layer=a.MAPS[layer],case=case,n=v.held.sum(),
              nfit=v.train.sum(),positions=v.test[v.held].sum())
    point=np.log(ratios(p))
    out={k:[] for k in ['fold','grid','delete','main']}
    stats=[]
    for width,phase in s.GRID:
        reg=s.s.region(v.ra,width,phase)
        ids,lost,z=deletions(tab,fold,q,reg)
        df=len(ids)-1
        sd=np.sqrt(df)*z.std(axis=0)
        half=t.isf(.00625,df)*sd
        stats.append([sd,point-half,point+half,z.min(axis=0),z.max(axis=0)])
        if case=='main':
            local=dict(**info,width=width,phase=phase,blocks=len(ids))
            for idx in [J,NAMES.index('flat'),NAMES.index('free')]:
                out['grid'].append(dict(**local,method=NAMES[idx],se_log=sd[idx],
                    low=np.exp(point[idx]-half[idx]),high=np.exp(point[idx]+half[idx])))
            for block,nlost,row in zip(ids,lost,z,strict=True):
                out['delete'].append(dict(**local,block=block,lost=nlost,ratio=np.exp(row[J])))
    stats=np.array(stats)
    if case=='main':
        out['fold']=[dict(**info,**row) for row in coeff]
    for j,tail in enumerate(tails(v,raw,signals)):
        tab=stats[:,:,j]
        out['main'].append(dict(**info,method=NAMES[j],baseline=NAMES[DEN[j]],power=p[j],
                rms=np.sqrt(p[j]),ratio=np.exp(point[j]),se_log=tab[:,0].max(),
                low=np.exp(tab[:,1].min()),high=np.exp(tab[:,2].max()),
                min_delete=np.exp(tab[:,3].min()),max_delete=np.exp(tab[:,4].max()),
                primary=int(j==J and case=='main' and layer<2),**tail))
    return out


def run():
    data=a.collect()
    out=[]
    for case in ['main','reverse','transfer','clear6','clear10','cluster','four']:
        for area in AREAS:
            for j in range(len(a.MAPS) if case=='main' else 2):
                result=analyze(data,area,j,case)
                out.append(result)
                r=result['main'][J]
                print(area,a.MAPS[j],case,r['n'],np.round([r[k] for k in ['ratio','low','high']],4),
                      flush=True)
    for key in out[0]:
        df=pd.DataFrame([row for res in out for row in res[key]])
        if key=='main' and df.primary.sum()!=4:
            raise ValueError('primary count')
        a.write(key,df)


if __name__=='__main__':
    run()
