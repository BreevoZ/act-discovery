"""Z43. Orientation diagnostics for the residual under translated source masks."""
import numpy as np
import pandas as pd
from . import direction_extract as x,bearing_sign as flips
from .inference import group_sum
from .compact import write_csv

b,s=x.b,x.b.s
N,M=len(x.RADII),len(x.AXES)
L=b.DESIGNS.index('local')
FOCUS=(list(x.RADII).index(4.),0)
MODE=['even','odd','positive','negative']
PART=['observed','predicted','residual','clear']
ANNULUS=['all','off_ra']
OFF_RA=(x.AXES>7.5)&(x.AXES<172.5)
FILES=['audit','survey','axes','radial','rank','scan','regions','profile','checks']


def estimate(z):
    # Extend Z43's two products by zero in the optional anchor split.
    # The total estimator and centering are invariant to this partition.
    raw=z['table']
    padded=np.concatenate([raw,np.zeros_like(raw[:,:,:2])],axis=2)
    optical=z['q'],z['h']
    def compact(u):
        net=u[:,:,0,0]-u[:,:,0,1]
        v=np.einsum('db,nbkp->ndkp',b.m.DESIGN,net,optimize=True)
        obs,pred,clear=np.moveaxis(v,-1,0)
        return np.stack([obs,pred,obs-pred,clear],axis=-1)
    return tuple(compact(v) for v in b.uncertainty(padded,*optical))


def split(v):
    shape=v.shape[:-1]
    parts=v[...,1:].reshape(shape+(N,M,2))
    neg,pos=parts[...,0],parts[...,1]
    return np.stack([.5*(pos+neg),.5*(pos-neg),pos,neg],axis=-1)


def control(z,terms,scores):
    # Independent denominator refit and direct evaluation under continuous weights.
    rng=np.random.default_rng(51641)
    ray=rng.uniform(-1.,1.,len(terms))
    def refit(delta):
        w=1.+delta*ray
        q=w@z['q']
        h=np.einsum('n,nbwi->bwi',w,z['h'])@b.d.t.al.TRACE
        raw=np.einsum('n,nbikp->bikp',w,z['table'])
        v=(raw[:,3]-raw[:,4]-np.einsum('bi,bikp->bkp',
              (h[:,0]-h[:,1])/q[:,None],raw[:,:3]))/q[:,None,None]
        y=np.einsum('db,bkp->dkp',b.m.DESIGN,v)
        return y[...,0]-y[...,1]
    h=1.e-4
    dv=(8.*(refit(.5*h)-refit(-.5*h))-refit(h)+refit(-h))/(6.*h)
    exact=refit(0.)
    u=np.einsum('n,ndk->dk',ray,scores[...,2])
    np.testing.assert_allclose(u,dv,atol=2.e-10)
    np.testing.assert_allclose(exact,terms[...,2].sum(axis=0),atol=1.e-12)
    prev=pd.read_csv(s.OUT/'detector_footprint.csv')
    prev=prev.query("area=='west' and field=='clean' and foot=='D'")
    delta=0.
    for row in prev.itertuples():
        j=b.DESIGNS.index(row.design)
        w=b.d.m.OFFSETS
        if row.tag.startswith('even'):
            select=abs(w)==int(row.tag[4:])
        else:
            select=w==int(row.tag)
        y=terms[:,j,:,2][:,x.ORIGINAL[select]].mean(axis=1)
        t=scores[:,j,:,2][:,x.ORIGINAL[select]].mean(axis=1)
        delta=max(delta,abs(y.sum()-row.value),abs(s.scale(t)-row.se))
    if len(prev)!=60 or delta>1.e-12:
        raise ArithmeticError('Z42 profiles')
    return dict(point=abs(exact-terms[...,2].sum(axis=0)).max(),derivative=abs(dv-u).max(),
         historical=len(prev),previous=delta)


def scan(y,index):
    shape=y.shape[1:]
    v=y.reshape(len(y),-1)
    norm=np.linalg.norm(v,axis=0)
    if (norm<1.e-14).any():
        raise ValueError('empty sign statistic')
    z=v/norm
    u=z.sum(axis=0)
    p,adj,detail=flips.probabilities(z,u,index)
    info=dict(**detail,index=index,areas=len(y),tests=len(u),maximum=max(abs(u)),p=adj.min())
    return tuple(item.reshape(shape) for item in [norm,u,p,adj]),info


def ranks(row):
    # Absolute ranks, ties resolved conservatively using a tiny tolerance.
    return (np.abs(row)>=abs(row[FOCUS])-1.e-13).sum()


def examine(terms,scores,out):
    raw=split(terms[:,L,:,2])
    du=split(scores[:,L,:,2])
    clear=split(terms[:,L,:,3])
    total=raw.sum(axis=0)
    se=s.scale(du)
    t=total/se
    stat,detail=scan(raw[:,:,:,0],240)
    out['scan'].append(dict(family='even',**detail))
    full,detail=scan(raw,240)
    out['scan'].append(dict(family='directions',**detail))
    np.testing.assert_allclose(stat[1],full[1][...,0],atol=1.e-12)
    for i,r in enumerate(x.RADII):
        for j,angle in enumerate(x.AXES):
            for k,name in enumerate(MODE):
                idx=i,j,k
                scale,u,flip,p=[v[idx] for v in full]
                out['axes'].append(dict(radius=r,axis=angle,mode=name,dx=x.STEP[i,j,0],
                    dy=x.STEP[i,j,1],value=total[idx],se=se[idx],t=t[idx],clear=clear[:,i,j,k].sum(),
                    scale=scale,u=u,flip=flip,all_adjusted=p,even_adjusted=stat[3][i,j] if k==0 else np.nan))
    for key,base in zip(['value','t','u'],[total[...,0],t[...,0],stat[1]]):
        fixed=base[FOCUS[0]]
        near=base[FOCUS[0],OFF_RA]
        out['rank'].append(dict(metric=key,target=base[FOCUS],axes=len(fixed),
             rank=np.count_nonzero(abs(fixed)>=abs(fixed[0])-1.e-13),
             search=base.size,global_rank=ranks(base),axis_mean=fixed.mean(),
             axis_sd=fixed.std(ddof=1),off_mean=near.mean(),off_sd=near.std(ddof=1),
             negative=np.count_nonzero(fixed<0.),off_negative=np.count_nonzero(near<0.)))
    return raw,du


def averages(y):
    r=split(y)
    return np.stack([r[...,0].mean(axis=-1),r[...,OFF_RA,0].mean(axis=-1)],axis=-1)


def radial(terms,scores,out):
    a=averages(terms[:,L,:,2])
    q=averages(scores[:,L,:,2])
    inner=averages(terms[:,L,:,3])
    base=averages(terms[:,L,:,0])
    pred=averages(terms[:,L,:,1])
    info,detail=scan(a,241)
    out['scan'].append(dict(family='radial',**detail))
    for i,r in enumerate(x.RADII):
        for j,mode in enumerate(ANNULUS):
            norm,u,p,adj=[v[i,j] for v in info]
            out['radial'].append(dict(radius=r,subset=mode,axes=int(M if j==0 else OFF_RA.sum()),
               value=a[:,i,j].sum(),se=s.scale(q[:,i,j]),scale=norm,u=u,flip=p,adjusted=adj,
               clear=inner[:,i,j].sum(),observed=base[:,i,j].sum(),predicted=pred[:,i,j].sum()))


def profiles(terms,scores,out):
    for j,key in enumerate(b.DESIGNS):
        if key=='mix':
            continue
        for v,name in enumerate(PART):
            t,u=terms[:,j,:,v],scores[:,j,:,v]
            fixed=split(t)[:,:,:,0]
            error=split(u)[:,:,:,0]
            i=FOCUS[0]
            avg=fixed[:,i,OFF_RA].mean(axis=1)
            delta=fixed[:,i,0]-avg
            row=error[:,i,0]-error[:,i,OFF_RA].mean(axis=1)
            for k,axis in enumerate(x.AXES):
                out['profile'].append(dict(design=key,metric=name,axis=axis,
                    value=fixed[:,i,k].sum(),se=s.scale(error[:,i,k])))
            out['checks'].append(dict(design=key,metric=name,target=fixed[:,i,0].sum(),
                target_se=s.scale(error[:,i,0]),off=avg.sum(),off_se=s.scale(error[:,i,OFF_RA].mean(axis=1)),
                difference=delta.sum(),se=s.scale(row),observed_axes=M,off_axes=OFF_RA.sum()))


def region(z,raw,du,out):
    target=raw[:,FOCUS[0],0,0]
    off=raw[:,FOCUS[0],OFF_RA,0].mean(axis=1)
    u=du[:,FOCUS[0],0,0]
    v=du[:,FOCUS[0],OFF_RA,0].mean(axis=1)
    for k,(width,offset) in enumerate(s.a.GEO):
        block=s.a.merge_blocks(z['block'],width,offset)
        a=group_sum(np.stack([target,off,target-off],axis=1),block)
        q=group_sum(np.stack([u,v,u-v],axis=1),block)
        info,detail=scan(a,242+k)
        for i,key in enumerate(['ra','off_ra','difference']):
            norm,stat,flip,adj=[v0[i] for v0 in info]
            out['regions'].append(dict(width=width,offset=offset,groups=len(a),kind=key,
                 **s.inference(a[:,i].sum(),q[:,i]),scale=norm,u=stat,flip=flip,adjusted=adj,
                 draws=detail['draws'],seed=detail['seed'],exact=detail['exact']))


def finish(out):
    for key,rows in out.items():
        write_csv(s.OUT/('direction_'+key+'.csv'),pd.DataFrame(rows))


def run():
    z,err=x.collect(read_only=True)
    terms,scores=estimate(z)
    out={k:[] for k in FILES}
    out['audit'].append(dict(**control(z,terms,scores),q=err[0],h=err[1],moment=err[2],
        direct=z['err'].max(),checks=z['count'].sum(),pairs=z['pairs'].sum(),
        lost=z['lost'].sum(),strict=z['strict'].sum(),strict_lost=z['strict_lost'].sum()))
    out['survey']=[{k:z[k][j] for k in ['block','pairs','lost','strict','strict_lost','err','count']}
                   for j in range(len(z['block']))]
    raw,du=examine(terms,scores,out)
    radial(terms,scores,out)
    profiles(terms,scores,out)
    region(z,raw,du,out)
    for key in ['audit','rank','scan']:
        print(pd.DataFrame(out[key]).to_string(index=False))
    finish(out)


if __name__=='__main__':
    run()
