"""Z45. Chance-subtracted position moments with block re-estimation of the controls."""
import numpy as np
import pandas as pd
from . import astrometry_pairs as p
from .measure import sky_blocks

RNG=637715
SAMPLE=['single','horizontal','vertical','for_horizontal','for_vertical']
MOMENT=['fields','on','background','excess','rate','w','n','ww','nn','wn','q','trace',
        'q_centered','trace_centered']
TARGET=['horizontal','vertical','narrow','cross','centered','parallel_gain',
        'across_gain','total_gain','h_rate','v_rate','h_w','h_n','v_w','v_n']


def moments(z,n,radius=40.,control='offset',threshold=0.,unique=False):
    """One additive vector per ACT region, including all pair contributions."""
    if radius>60. or control not in ['offset','annulus','none']:
        raise ValueError('aperture')
    use=z['cts']>=threshold
    i=z['center']
    s=z['slot']
    w=z['west'].copy()
    v=z['north'].copy()
    r=np.hypot(w,v)
    hit=use&(r<=radius)
    on=hit&(s==0)
    if unique:
        if control=='annulus':
            raise ValueError('cannot compare')
        num=np.bincount(i[hit]*(p.NCTRL+1)+s[hit],minlength=n*(p.NCTRL+1))
        hit&=num[i*(p.NCTRL+1)+s]==1
        on&=hit
    if control=='offset':
        sub=hit*(s!=0)/p.NCTRL
    elif control=='annulus':
        # Send a uniform spherical annulus to a uniform disk, preserving bearing.
        k=use&(s==0)&(r>60.)&(r<=120.)
        area=lambda a:np.sin(a*(p.geo.ARCMIN/120.))**2
        ratio=area(radius)/(area(120.)-area(60.))
        sub=k*ratio
        scale=120.*np.arcsin(np.sqrt((area(r[k])-area(60.))*ratio))/(p.geo.ARCMIN*r[k])
        w[k]*=scale
        v[k]*=scale
    else:
        sub=np.zeros(len(i))
    def b(x):
        return np.bincount(i,weights=x,minlength=n)
    signed=on-sub
    return np.column_stack([np.ones(n),b(on),b(sub),b(signed),b(signed*w),
                            b(signed*v),b(signed*w*w),b(signed*v*v),b(signed*w*v)])


def scale(x):
    """Normalize a group of sums. Divide moments by net excess, rates by fields."""
    a,b,c,d,e,f,g,h,i=np.moveaxis(x,-1,0)
    with np.errstate(invalid='ignore',divide='ignore'):
        safe=np.where(d>0,d,np.nan)
        w,n,ww,nn,wn=(v/safe for v in [e,f,g,h,i])
        return np.stack([a,b,c,d,d/a,w,n,ww,nn,wn,ww-nn,ww+nn,
                    ww-nn-w*w+n*n,ww+nn-w*w-n*n],axis=-1)


def reduce(t,data,mask,width=6.,offset=0.,strata=10.):
    """Region x type x declination x additive moment."""
    q=(t['mask'].values=='S')&np.isin(t.group.values,p.c.AXES)&mask
    k=t.loc[q]
    group=pd.Categorical(k.group,categories=p.c.AXES).codes
    lat=np.floor(k.dec.values/strata) if strata<180. else np.zeros(len(k))
    ref=np.unique(lat[group==0])
    good=np.isin(lat,ref)
    g=group[good]
    if set(g)!={0,1,2}:
        raise ValueError('missing groups')
    keep=k.loc[good]
    sky=sky_blocks(keep.ra.values,keep.dec.values,width,offset)
    b,i=np.unique(sky,return_inverse=True)
    d,j=np.unique(lat[good],return_inverse=True)
    accum=np.zeros((len(b),3,len(d),data.shape[1]))
    np.add.at(accum,(i,g,j),data[q][good])
    return accum,b,d,int((~good).sum())


def estimate(s):
    """Any leading resampling dimensions. Preserve the joint standardization."""
    groups=[s[...,j,:,:].sum(axis=-2) for j in range(3)]
    count=s[...,0,:,0]
    for j in [1,2]:
        target=s[...,j,:,0]
        with np.errstate(invalid='ignore',divide='ignore'):
            weight=np.where(target>0,target/np.where(count>0,count,np.nan),0.)
        groups.append(np.sum(weight[...,None]*s[...,0,:,:],axis=-2))
    out=scale(np.stack(groups,axis=-2))
    h,v,a,b=[out[...,j,:] for j in range(1,5)]
    get=lambda z,key:z[...,MOMENT.index(key)]
    def contrast(key):
        return get(a-h,key),get(b-v,key)
    w1,w2=contrast('ww')
    n1,n2=contrast('nn')
    q1,q2=contrast('q')
    c1,c2=contrast('q_centered')
    p1,p2=contrast('wn')
    values=[q1,-q2,.5*(q1-q2),p1-p2,.5*(c1-c2),.5*(w1+n2),.5*(w2+n1),
            .5*(w1+n1+w2+n2),get(h-a,'rate'),get(v-b,'rate'),
            get(h,'w'),get(h,'n'),get(v,'w'),get(v,'n')]
    return out,np.stack(values,axis=-1)


def jack(value,loo):
    m=len(loo)
    delta=loo-loo.mean(axis=0)
    return np.sqrt((m-1.)/m*np.sum(delta*delta,axis=0))


def resample(a,size,seed=RNG):
    rng=np.random.default_rng(seed)
    n=len(a)
    out=[]
    for start in range(0,size,500):
        weights=rng.multinomial(n,np.ones(n)/n,size=min(size-start,500))
        sums=(weights@a.reshape(n,-1)).reshape((-1,)+a.shape[1:])
        out.append(estimate(sums)[1])
    return np.concatenate(out)


def sign_test(value,loo,reps=99999,seed=RNG+1):
    """Wild block signs on recentered jackknife pseudovalues, a sensitivity test."""
    n=len(loo)
    influence=(n-1.)*(loo.mean()-loo)
    x=value+influence
    rng=np.random.default_rng(seed)
    k=0
    for i in range(0,reps,2000):
        s=rng.integers(0,2,(min(reps-i,2000),n),dtype=np.int8)
        k+=np.count_nonzero(abs((2.*s-1.)@x)>=abs(x.sum())-1.e-9)
    return (1+k)/(1.+reps)


def case(t,z,name,out,area=None,width=6.,offset=0.,strata=10.,draws=0,**kwargs):
    y=moments(z,len(t),**kwargs)
    if area is None:
        area=np.ones(len(t),bool)
    a,blocks,d,drop=reduce(t,y,area,width,offset,strata)
    sums=a.sum(axis=0)
    u,theta=estimate(sums)
    ru,rt=estimate(sums-a)
    if not np.isfinite(theta).all() or not np.isfinite(rt).all():
        raise ValueError('unstable leave-one-out '+name)
    su,st=jack(u,ru),jack(theta,rt)
    if draws:
        sample=resample(a,draws)
    if name=='main':
        for j,val in enumerate(d):
            for i,key in enumerate(SAMPLE[:3]):
                out['strata'].append(dict(group=key,dec_low=val*strata,fields=sums[i,j,0],
                      blocks=(a[:,i,j,0]>0).sum(),excess=sums[i,j,3]))
    for j,key in enumerate(SAMPLE):
        out['moments'].append(dict(test=name,group=key,blocks=len(a),drop=drop,
             **dict(zip(MOMENT,u[j])),**dict(zip([key+'_se' for key in MOMENT],su[j]))))
    for j,key in enumerate(TARGET):
        row=dict(test=name,statistic=key,blocks=len(a),value=theta[j],se=st[j],
            loo_min=rt[:,j].min(),loo_max=rt[:,j].max(),draws=draws)
        out['direction'].append(row)
        if not draws:
            continue
        s=sample[:,j]
        v=s[np.isfinite(s)]
        pct=np.percentile(v,[.5,2.5,50.,97.5,99.5])
        out['bootstrap'].append(dict(**row,valid=len(v),mean=v.mean(),sd=v.std(ddof=1),lo99=pct[0],
           lo95=pct[1],median=pct[2],hi95=pct[3],hi99=pct[4],
           opposite=np.sum(v*np.sign(theta[j])<=0.)))
    k=TARGET.index('narrow')
    if draws:
        out['sign'].append(dict(test=name,value=theta[k],draws=99999,p=sign_test(theta[k],rt[:,k])))
    if name=='main':
        for j,b in enumerate(blocks):
            out['influence'].append(dict(block=b,fields=a[j,:,:,0].sum(),excess=a[j,:,:,3].sum(),
                  omitted=rt[j,k],shift=rt[j,k]-theta[k]))
    print(name,len(a),np.round([theta[k],st[k],*theta[:2]],4),flush=True)


def run():
    out={k:[] for k in ['moments','direction','bootstrap','influence','sign','strata']}
    t,_=p.sample()
    z=p.data(t)
    case(t,z,'main',out,draws=9999)
    for v in [20,25,30,35,45,50,60]:
        case(t,z,'r'+str(v),out,radius=v)
    for v in ['annulus','none']:
        case(t,z,v,out,control=v)
    case(t,p.data(t,'raw'),'raw',out)
    case(t,z,'single_match',out,unique=True)
    for v in [10.,20.,40.]:
        case(t,z,'counts'+str(int(v)),out,threshold=v)
    for w,o in [(6,3),(9,0),(12,0),(18,9)]:
        case(t,z,'blocks'+str(w)+'_'+str(o),out,width=w,offset=o,draws=4999)
    case(t,z,'fine',out,strata=5.)
    case(t,z,'pooled',out,strata=360.)
    for label,cond in [('l_low',t.lon<270.),('b_low',t.lat<0.),('south',t.dec<-30.)]:
        case(t,z,label,out,area=cond.values)
        case(t,z,'other_'+label,out,area=~cond.values)
    for key,data in out.items():
        p.write(key,pd.DataFrame(data))


if __name__=='__main__':
    run()
