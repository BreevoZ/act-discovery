"""Z70. Training cost, held-out map prediction, and transfer across flux."""
from dataclasses import dataclass
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_predict as z,stack_cost as a
from .compact import write_csv

b=z.b
K=z.K
D=2*K
ORDER=np.r_[z.IN,z.T]
GROUPS=['low','bright','5_10','10_20','20_50']
TERMS=['main','outer']
MODELS=['unconstrained','bright_only','half','both','only_B','only_Y']
FULL=MODELS.index('both')
VARIANTS=[('bright_only',slice(1,2),None),('both',slice(2),None),
          ('only_B',slice(2),np.arange(K)),('only_Y',slice(2),np.arange(K,2*K))]
EPS=.10


def write(key,rows):
    write_csv(b.o.ROOT/'results'/('radio_cost_'+key+'.csv'),pd.DataFrame(rows))


def second(gram):
    h=gram[...,1:,1:]/gram[...,:1,:1]
    return h[...,ORDER,:][...,ORDER]


def pool(fold,values):
    return (fold@values.reshape(len(values),-1)).reshape((len(fold),)+values.shape[1:])


@dataclass
class Inputs:
    cells: np.ndarray
    train: np.ndarray
    size: np.ndarray
    stack: np.ndarray
    control: np.ndarray
    n: np.ndarray
    x: np.ndarray


def inputs(data,cut='main'):
    q=z.survey(data,train='low',labels=GROUPS)
    r=z.survey(data,train='bright',labels=GROUPS)
    u=q if cut=='main' else z.survey(data,cut=cut,labels=GROUPS)
    # No intermediate-flux source or control moment is allowed in training.
    return Inputs(q.cells,q.training+r.training,q.n[:,:2],q.x[:,:2,ORDER],
                  q.grams['ref'],u.n,u.x[...,ORDER])


def north_south(cells,north=True):
    test=((cells//1000>=15)==north).astype(float)[None,:]
    return SimpleNamespace(keys=np.array([-1]),test=test,train=1.-test)


def fit(moment,anchors):
    w=a.least_squares(moment,D)
    c=moment[...,:D,:D]
    v=anchors[...,:D]
    err=anchors[...,D:]-v@a.tr(w)
    out={}
    for label,rows,use in VARIANTS:
        out[label]=a.adjust(c,v[...,rows,:],err[...,rows,:],use)
    delta=out['both']
    out['half']=a.Correction(.5*delta.slope,delta.geometry,.25*delta.cost)
    out['unconstrained']=a.Correction(np.zeros_like(w),delta.geometry,np.zeros_like(delta.cost))
    coeff=np.stack([w+out[key].slope for key in MODELS],axis=-3)
    cost=np.stack([out[key].cost for key in MODELS],axis=-2)
    return coeff,cost,out


def summary(s,f,keep):
    train=f.train*keep
    n=pool(train,s.size)
    if (n<=0.).any():
        raise ValueError('unrepresented training endpoint')
    anchors=pool(train,s.stack)/n[...,None]
    controls=pool(train,s.train)
    moment=second(controls)
    coeff,cost,out=fit(moment,anchors)
    return controls,n,anchors,moment,coeff,cost,out


def evaluate(s,f,keep,full=False):
    controls,n,anchors,moment,w,cost,out=summary(s,f,keep)
    test=f.test*keep
    gram=pool(test,s.control)
    # Some folds have zero validation mass after a regional deletion.
    j=gram[:,0,0]>0.
    raw=gram[j][:,1:,1:][:,ORDER,:][:,:,ORDER]
    ms=a.loss(w[j],raw[:,None,:,:]).sum(axis=0)/gram[:,0,0].sum()
    count=pool(test,s.n)
    mass=count.sum(axis=0)
    y=pool(test,s.x)
    if (mass<=0.).any() or not np.isfinite(ms).all() or np.any(ms<=0.):
        raise ValueError('test support')
    errors=y[:,None,:,D:]-y[:,None,:,:D]@a.tr(w)
    bias=errors.sum(axis=0)/mass[None,:,None]
    rms=np.sqrt(ms)
    if not full:
        return bias,rms
    truth=y[...,D:].sum(axis=0)/mass[:,None]
    # Coordinates of the validation input means along the two training rows.
    dual=z.algebra.right(anchors[...,:D],moment[...,:D,:D])
    coordinates=z.algebra.right(y[...,:D]@a.tr(dual),out['both'].geometry)
    shift=anchors[...,D:]-anchors[...,:D]@a.tr(w[:,0])
    projected=coordinates@shift
    np.testing.assert_allclose(projected,errors[:,0]-errors[:,FULL],rtol=1.e-9,atol=1.e-8)
    return bias,rms,SimpleNamespace(w=w,cost=cost,out=out,controls=controls,n=n,
        anchors=anchors,moment=moment,count=count,errors=errors,mass=mass,truth=truth,
        total=gram[:,0,0].sum(),coords=coordinates.sum(axis=0)/mass[:,None])


def diagnostic(tag,f,v,out):
    train_loss=a.loss(v.w,v.moment[:,None])
    np.testing.assert_allclose(train_loss,train_loss[:,:1]+v.cost,atol=1.e-10)
    for h,key in enumerate(f.keys):
        base=dict(case=tag,parent=key,controls=v.controls[h,0,0],
                  faint=v.n[h,0],bright=v.n[h,1])
        for j,model in enumerate(MODELS):
            g=v.out[model].geometry[h]
            if model in ['both','only_B','only_Y']:
                dist=np.sqrt(g.diagonal())
                out['geometry'].append(dict(**base,model=model,low_norm=dist[0],
                    bright_norm=dist[1],cosine=g[1,0]/np.prod(dist),condition=np.linalg.cond(g)))
            for k,term in enumerate(b.FEATURES):
                start=train_loss[h,0,k]
                end=train_loss[h,j,k]
                out['cost'].append(dict(**base,model=model,term=term,base_ms=start,
                          cost=v.cost[h,j,k],rms=np.sqrt(end),extra=np.sqrt(end)-np.sqrt(start)))
                if tag=='main' and model in ['unconstrained','both']:
                    cols={side+'_'+label:coef for side,piece in zip('BY',np.split(v.w[h,j,k],2),strict=True)
                          for label,coef in zip(b.FEATURES,piece,strict=True)}
                    out['weights'].append(dict(parent=key,model=model,term=term,**cols))
                if term in TERMS and tag=='main' and model in ['unconstrained','both']:
                    for l,band in enumerate(GROUPS):
                        out['block'].append(dict(parent=key,model=model,term=term,band=band,
                              n=v.count[h,l],error_sum=v.errors[h,j,l,k]))


def describe(s,f,tag,out):
    bias,rms,v=evaluate(s,f,np.ones(len(s.cells)),True)
    standard=tag not in ['stable','ten']
    if standard:
        diagnostic(tag,f,v,out)
    for j,band in enumerate(GROUPS):
        out['mix'].append(dict(case=tag,band=band,n=v.mass[j],low=v.coords[j,0],
                           bright=v.coords[j,1]))
    scales=[(6,0),*z.m.SCALES] if tag=='main' else [(6,0)]
    for scale in scales:
        blocks=z.p.group(s.cells,scale)
        keys=np.unique(blocks)
        uu,vv=zip(*(evaluate(s,f,(blocks!=k).astype(float)) for k in keys),strict=True)
        u=np.stack(uu)
        d=np.stack(vv)
        base=dict(case=tag,width=scale[0],offset=scale[1],blocks=len(keys))
        e,paired=z.se(u),z.se(u[:,0:1]-u)
        er,extra=z.se(d),z.se(d-d[:,0:1])
        print(tag,scale,len(keys),flush=True)
        for j,model in enumerate(MODELS):
            for k,term in enumerate(b.FEATURES):
                if scale!=(6,0) and (term not in TERMS or j not in [0,FULL]):
                    continue
                meta=dict(**base,model=model,term=term)
                if standard:
                    out['loss'].append(dict(**meta,n=v.total,rms=rms[j,k],se=er[j,k],
                        extra=rms[j,k]-rms[0,k],extra_se=extra[j,k],
                        delta_ms=rms[j,k]**2-rms[0,k]**2))
                for l,band in enumerate(GROUPS):
                    if scale!=(6,0) and l<2:
                        continue
                    key='main' if scale==(6,0) else 'coarse'
                    out[key].append(dict(**meta,band=band,n=v.mass[l],truth=v.truth[l,k],
                        predicted=v.truth[l,k]-bias[j,l,k],value=bias[j,l,k],se=e[j,l,k],
                        change=bias[0,l,k]-bias[j,l,k],change_se=paired[j,l,k],
                        lo_delete=u[:,j,l,k].min(),hi_delete=u[:,j,l,k].max()))


def bounds(x,se,df,family):
    width=t.isf(.05/(2*family),df)*se
    return np.min(x-width),np.max(x+width)


def absbounds(lo,hi):
    return max(0.,lo,-hi),max(abs(lo),abs(hi))


def tests(out):
    r=pd.DataFrame(out['main']+out['coarse'])
    r=r[(r['case']=='main')&r.term.isin(TERMS)&r.band.isin(GROUPS[2:])].copy()
    for (band,term),h in r.groupby(['band','term']):
        q=h[h.model=='both']
        y=h[h.model=='unconstrained']
        if len(q)!=7 or len(y)!=7:
            raise ValueError('regional partitions')
        row=q[q.width==6].iloc[0]
        low,high=bounds(q.value,q.se,q.blocks-1,6)
        small,large=absbounds(*bounds(q.value,q.se,q.blocks-1,12))
        left,right=absbounds(*bounds(y.value,y.se,y.blocks-1,12))
        point=y.value.iloc[0]
        out['test'].append(dict(band=band,term=term,n=row.n,truth=row.truth,base=point,
             value=row.value,se=row.se,low=low,high=high,inside=int(max(-low,high)<=EPS),
             reduction=abs(point)-abs(row.value),red_low=left-large,red_high=right-small,
             min_delete=q.lo_delete.min(),max_delete=q.hi_delete.max()))


def run():
    out={k:[] for k in ['main','coarse','loss','mix','geometry','cost','weights','block','test']}
    data=b.collect()
    s=inputs(data)
    main=z.Folds(s.cells)
    for tag,f in [('main',main),('guard',z.Folds(s.cells,guard=18.)),
            ('north',north_south(s.cells)),('south',north_south(s.cells,False)),
            ('stable',main),('ten',main)]:
        current=inputs(data,tag) if tag in ['stable','ten'] else s
        describe(current,f,tag,out)
    tests(out)
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for key,rows in out.items():
        write(key,rows)


if __name__=='__main__':
    run()
