"""Z122. Bound mean-response loss on all native layouts and refit by sky deletion."""
import numpy as np
from . import act_filter_envelope as e,act_filter_program as p

a,b,f=e.a,e.b,e.f
F=f.FOLDS
METHOD=['robust','free','scale']
FACTOR=1./(1.-e.TARGET)**2


def pack(v):
    """Sums before deleting a block. One row per anchor and role."""
    x=e.contrasts(v.x,v.d[:,:,1]).astype(np.longdouble)
    def moment(mask):
        weight=mask/mask.sum(axis=1,keepdims=True)
        return (x.swapaxes(1,2)@(x*weight[:,:,None])).reshape(len(x),-1)
    return np.column_stack([np.ones(len(x)),moment(v.fit),moment(v.test)])


def trials(v):
    tab=pack(v)
    fold=v.fold()
    base=f.rowsum(tab,fold,F)
    full=[base[None]]
    grids=[]
    offset=1
    for width,phase in f.s.GRID:
        lab=f.s.s.region(v.ra,width,phase)
        ids,index=np.unique(lab,return_inverse=True)
        blocks=f.rowsum(tab,F*index+fold,len(ids)*F).reshape(len(ids),F,-1)
        full.append(base[None]-blocks)
        grids.append((width,phase,slice(offset,offset+len(ids)),ids,blocks[:,:,0].sum(axis=1)))
        offset+=len(ids)
    q=np.concatenate(full)
    if q[:,:,0].min()<1.:
        raise ArithmeticError('empty test fold')
    fit=q[:,:,1:26]
    train=(fit.sum(axis=1,keepdims=True)-fit).reshape(-1,5,5).astype(float)
    test=q[:,:,26:].reshape(-1,5,5)
    return q[:,:,0].astype(int),train,test,grids


def weights(train,env):
    fit=p.solve(train,env.matrix,e.CAP)
    # Project onto the free ray for a simpler, feasible comparator.
    fit['scale']=fit['free']*np.minimum(1.,e.CAP/np.maximum(fit['unconstrained'],e.CAP))[:,None]
    co=np.stack([fit['c'],fit['free'],fit['scale']],axis=1)
    fit['guard']=env.guard(fit['c'],fit['support'])
    fit['guard_scale']=env.guard(fit['scale'],np.minimum(fit['unconstrained'],e.CAP))
    if max(fit['guard'].max(),fit['guard_scale'].max())>e.TARGET:
        raise ArithmeticError('outside target')
    check=abs(env.matrix@co[:F].reshape(-1,4).T).max(axis=0).reshape(F,-1)
    np.testing.assert_allclose(check[:,:2],np.column_stack([fit['support'][:F],
                                fit['unconstrained'][:F]]),atol=1.e-11,rtol=1.e-12)
    w=np.concatenate([np.ones_like(co[:,:,:1]),co],axis=2)
    power=(w[:,0:1]@train@w[:,0:1].swapaxes(-2,-1)).ravel()/train[:,0,0]
    np.testing.assert_allclose(power,fit['power'],atol=2.e-10,rtol=0.)
    return w,fit


def direct(v,w,ratio,train):
    x=e.contrasts(v.x,v.d[:,:,1])
    fold=v.fold()
    out=[]
    for j in range(F):
        sel=fold!=j
        data=(x[sel]/np.sqrt(v.fit[sel].sum(axis=1))[:,None,None])[v.fit[sel]]
        np.testing.assert_allclose(data.T@data,train[j],atol=1.e-10,rtol=1.e-11)
        free=np.linalg.lstsq(data[:,1:],-data[:,0],rcond=None)[0]
        np.testing.assert_allclose(free,w[j,1,1:],atol=1.e-7,rtol=1.e-7)
    y=np.einsum('ijk,imk->ijm',x,w[fold])
    val=np.concatenate([x[:,:,:1],y],axis=-1)
    individual=(v.test[:,:,None]*val**2).sum(axis=1)/v.test.sum(axis=1,keepdims=True)
    base=individual[:,0]
    np.testing.assert_allclose(individual[:,1:].sum(axis=0)/base.sum(),ratio,atol=2.e-11,rtol=0.)
    for t in individual[:,1:].T:
        level=np.maximum(base/base.mean(),t/t.mean())
        keep=level.argsort()[:int(.99*len(t))]
        out.append(dict(trim=t[keep].sum()/base[keep].sum(),
                 share=t.max()/t.sum(),share_ref=base.max()/base.sum(),
                 mean_square=t.mean(),reference=base.mean()))
    return out


def analyze(v,area,layer,env):
    n,train,test,grids=trials(v)
    w,fit=weights(train,env)
    # Long double accumulation preserves small contributions in smooth maps.
    raw=np.einsum('imj,ijk,imk->im',w,test,w)
    ap=test[:,0,0]
    val=(raw.reshape(len(n),F,-1).sum(axis=1)/ap.reshape(len(n),F).sum(axis=1)[:,None]).astype(float)
    ratio=val[0]
    if np.any(val<=0.):
        raise ArithmeticError('power')
    diag=direct(v,w,ratio,train)
    out={k:[] for k in ['main','grid','fold','delete','solver']}
    key=dict(area=area,layer=layer)
    intervals=[]
    for width,phase,i,blocks,lost in grids:
        z=np.log(val[i])
        df=len(z)-1
        sd=np.sqrt(df)*z.std(axis=0)
        span=f.t.isf(.00625,df)*sd
        low,high=ratio*np.exp(-span),ratio*np.exp(span)
        intervals.append([sd,low,high])
        hdr=dict(**key,width=width,phase=phase,blocks=len(blocks))
        out['grid'].append(dict(**hdr,se_log=sd[0],low=low[0],high=high[0],
                        upper=high[0]*FACTOR))
        for block,size,r in zip(blocks,lost,val[i],strict=True):
            out['delete'].append(dict(**hdr,block=block,lost=int(size),ratio=r[0],free=r[1],scale=r[2]))
    grid=np.array(intervals)
    for j,method in enumerate(METHOD):
        x=grid[:,:,j]
        bound=method!='free'
        out['main'].append(dict(**key,n=len(v.ra),positions=int(v.test.sum()),method=method,
              primary=int(j==0 and layer in a.MAPS[:2]),ratio=ratio[j],low=x[:,1].min(),high=x[:,2].max(),
              conservative=ratio[j]*FACTOR if bound else np.nan,
              upper=x[:,2].max()*FACTOR if bound else np.nan,
              min_delete=val[1:,j].min(),max_delete=val[1:,j].max(),**diag[j]))
        for l in range(F):
            out['fold'].append(dict(**key,fold=l,method=method,held=n[0,l],ratio=raw[l,j]/ap[l],
               **{f'c{k}':q for k,q in enumerate(w[l,j,1:])},
               condition=fit['condition'][l],
               constraint=[fit['support'][l],fit['unconstrained'][l],min(fit['unconstrained'][l],e.CAP)][j],
               active=fit['active'][l] if j==0 else np.nan,
               loc=fit['loc'][l] if j==0 else np.nan,gap=fit['gap'][l] if j==0 else np.nan,
               cost=fit['power'][l]-fit['base'][l] if j==0 else np.nan))
    out['solver'].append(dict(**key,programs=len(w),rows=len(env.matrix),support=fit['support'].max(),
          free_min=fit['unconstrained'].min(),free_max=fit['unconstrained'].max(),
          interior=(fit['steps']==0).sum(),guard=fit['guard'].max(),scale_guard=fit['guard_scale'].max(),
          shrink=fit['shrink'].min(),maxgap=abs(fit['gap']).max(),maxsteps=fit['steps'].max(),
          maxactive=fit['active'].max(),maxcond=fit['condition'].max(),minref=env.minimum))
    print(area,layer,np.round(ratio,6),out['main'][0]['upper'],out['solver'][0],flush=True)
    return out


def run():
    data=a.collect()
    out=[]
    for area in f.AREAS:
        sites=e.geometry(data,area)
        for limit in e.SEGMENTS:
            env=e.constraints(sites,limit)
            for j,layer in enumerate(a.MAPS):
                if e.STAR[layer]==limit:
                    v=f.panel(data,area,j)
                    np.testing.assert_array_equal(sites.mask,v.fit|v.test)
                    out.append(analyze(v,area,layer,env))
    for k in out[0]:
        rows=f.pd.DataFrame([r for t in out for r in t[k]])
        if k=='main' and rows.primary.sum()!=4:
            raise ArithmeticError('primary')
        a.write('robust_'+k,rows)


if __name__=='__main__':
    run()
