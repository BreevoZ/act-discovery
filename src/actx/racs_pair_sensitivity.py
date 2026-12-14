"""Z105b. Conditional sensitivity of the aligned disjoint displacements."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_pair_geometry as g

d=g.d
N=3000
N_SHUFFLE=9999
SEED=9741261
SCALES=[0.,1.,2.,3.,4.,5.,6.]


def displacement(f):
    if not 0.<f<1.:
        raise ValueError('fraction')
    def position(nu):
        ratio=f/(1.-f)*(nu/.8875)**(-.85)
        return ratio/(1.+ratio)
    return f-position(20.),f-position(1.3675)


def grids(ra):
    result=[]
    for width,phase in d.d.s.GRID:
        region=d.d.s.s.region(ra,width,phase)
        ids,n=np.unique(region,return_counts=True)
        mask=(region[None,:]!=ids[:,None]).astype(float)
        if len(ids)<3 or np.any(n>=len(ra)):
            raise ValueError('unsupported sky')
        matrix=mask/(len(ra)-n[:,None])
        residual=matrix-matrix.mean(axis=0)
        scale=t.isf(.025,len(ids)-1)*np.sqrt((len(ids)-1.)/len(ids))
        result.append(scale*residual)
    return result


def limits(h,x):
    v=x.mean(axis=1)
    width=np.zeros_like(v)
    for mat in h:
        p=x@mat.T
        width=np.maximum(width,np.sqrt(np.einsum('ij,ij->i',p,p)))
    return v,v-width,v+width


def trial(h,x):
    p,l,u=limits(h,x)
    return p,l,u,(l>0.).mean()


def injection(w,rotation,mask,seed,reps=N):
    """Keep measured pairing, use the same rotations for comparisons across injected scales."""
    rng=np.random.default_rng(seed)
    ra=w.ra.values
    if rotation=='source':
        block=np.arange(len(w))
    elif rotation=='region':
        block=np.unique(d.d.s.s.region(ra,12),return_inverse=True)[1]
    else:
        raise ValueError('rotation')
    angle=rng.uniform(-np.pi,np.pi,size=(reps,block.max()+1))[:,block]
    direction=np.exp(-1.j*(angle+np.deg2rad(w.pa.values)))
    a=w.a.values*direction
    b=w.b.values*direction
    noise=(a*b).real
    axis=rng.choice([-1,1],size=noise.shape)*mask[None,:]
    jitter=rng.standard_normal(noise.shape)
    hs=grids(ra)
    for f in [.10,.25,.50]:
        x,y=displacement(f)
        for sigma in [0.,30.,60.]:
            sd=np.deg2rad(sigma)
            v=axis*np.exp(1.j*sd*jitter)
            linear=((x*b+y*a)*v).real
            quad=x*y*(v*v).real
            for r in SCALES:
                truth=r*r*x*y*np.exp(-2.*sd**2)*mask.mean()
                obs,lo,hi,rate=trial(hs,noise+r*linear+r*r*quad)
                yield dict(rotation=rotation,seed=seed,affected=mask.sum(),n=len(mask),fraction=f,
                           axis_scatter=sigma,separation=r,shift20=r*x,shift_mid=r*y,reps=reps,
                           truth=truth,value=obs.mean(),bias=obs.mean()-truth,sigma=obs.std(ddof=1),
                           coverage=((lo<=truth)&(truth<=hi)).mean(),reject=rate,
                           negative=(hi<0.).mean(),mcse=np.sqrt(rate*(1.-rate)/reps))


def shuffled(w):
    a=w.a.values
    b=w.b.values
    pa=np.deg2rad(w.pa.values)
    axis=np.exp(-2.j*pa)
    pair=a*b
    base=pair*axis
    region=d.d.s.s.region(w.ra.values,12)
    local=np.column_stack((region,np.floor((w.dec+55.)/10.),w.elong.values>=.025))
    joint=np.unique(local,axis=0,return_inverse=True)[1]
    jobs=[('random',np.arange(len(w))),('sky_rotation',region),('all_axes',np.zeros(len(w),int)),
          ('local_axes',joint),('field_axes',w.p_field.values),('field_sign',w.p_field.values),
          ('tile_sign',w.tile.values),('swap_B',region)]
    for h,(name,labels) in enumerate(jobs):
        seed=SEED+100+h
        rng=np.random.default_rng(seed)
        lab,count=np.unique(labels,return_counts=True)
        ix=np.searchsorted(lab,labels)
        trial=np.zeros((N_SHUFFLE,2))
        for j in range(0,N_SHUFFLE,500):
            n=min(500,N_SHUFFLE-j)
            if name in ['random','sky_rotation']:
                spin=np.exp(2.j*np.pi*rng.random((n,len(lab))))[:,ix]
                y=base*spin
            elif name in ['tile_sign','field_sign']:
                y=base*rng.choice([1,-1],size=(n,len(lab)))[:,ix]
            else:
                order=np.argsort(ix,kind='stable')
                take=np.argsort(ix+rng.random((n,len(ix))),axis=1)
                pick=take[:,np.argsort(order)]
                np.testing.assert_array_equal(ix[pick],np.broadcast_to(ix,pick.shape))
                y=pair*axis[pick] if name!='swap_B' else a*axis*b[pick]
            z=y.mean(axis=1)
            trial[j:j+n,0]=z.real
            trial[j:j+n,1]=z.imag
        for i,(key,v) in enumerate([('q',base.real.mean()),('q45',base.imag.mean())]):
            x=trial[:,i]
            lo,hi=np.quantile(x,[.025,.975])
            yield dict(method=name,term=key,seed=seed,reps=len(x),blocks=len(count),
                       singles=(count==1).sum(),value=v,mean=x.mean(),sd=x.std(ddof=1),
                       low=lo,high=hi,left=(1+(x<=v).sum())/(1+len(x)),
                       right=(1+(x>=v).sum())/(1+len(x)))


def neighbors(w,target):
    sel=w.at20.values&w.compact.values&(w.resolved.values==1)
    np.testing.assert_array_equal(w.r1[sel],target.r1)
    dist,j=d.neighbors(w,sel,~w.at20.values)
    out=[]
    a=target.a.values
    pa=target.pa.values
    actual=d.components(a,target.b.values,pa)['q']
    for k in [1,3,5,10]:
        c=w.z_mid.values[j]
        valid=dist[:,k:k+50]<=5.
        if valid.sum(axis=1).min()<20:
            raise ValueError('nearby support')
        ref=d.median(np.where(valid,c[:,k:k+50],np.nan+1.j*np.nan),axis=1)
        # Disjoint comparison sample and calibration list for both target and control.
        same=d.components(a,target.z_mid.values-ref,pa)['q']
        q=d.components(a,c[:,:k].mean(axis=1)-ref,pa)['q']
        y=np.column_stack([actual,same,q,same-q])
        for term,col in zip(['primary','center','other','center_minus_other'],y.T,strict=True):
            val,lo,hi=limits(grids(target.ra.values),col[None,:])
            out.append(dict(k=k,term=term,n=len(col),distance=np.median(dist[:,k-1]),
                            value=val[0],low=lo[0],high=hi[0]))
    return out


def run():
    w=d.sky(d.m.collect()[0])
    t=d.targets(w)
    target=t[g.masks(t)['flag1']]
    if len(target)!=200 or not np.isfinite(target.b).all():
        raise ValueError('missing primary support')
    null=list(shuffled(target))
    controls=neighbors(w,target)
    d.write('sensitivity_controls',controls)
    d.write('sensitivity_shuffle',null)
    rows=[]
    for j,rotation in enumerate(['source','region']):
        for i,mask in enumerate([np.ones(len(target),bool),target.elong.values>=.05]):
            rows.extend(injection(target,rotation,mask,SEED+2*j+i))
    d.write('sensitivity_power',rows)
    print(pd.DataFrame(rows).query("rotation=='region' and affected==200 and fraction==.25 and axis_scatter==0.")[[
         'separation','truth','value','coverage','reject']].to_string(index=False))


if __name__=='__main__':
    run()
