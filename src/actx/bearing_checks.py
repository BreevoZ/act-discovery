"""Z40. Nonlinear block refits of the orientation residual and the predicted amplitude."""
import numpy as np
from . import bearing_stats as a
from .inference import group_sum

x,b,s,m,v=a.x,a.b,a.s,a.m,a.b.v
SEED=3149162
DRAWS=4999


def summary(data,sep):
    # Keep the paired responses for all seven gates and both lists, with
    # the near-minus-far window folded into each optical vector.
    n,h=data[0][:2]
    fields=sep[:,:,:,:2].sum(axis=4)
    return n,h[:,:,:,0]-h[:,:,:,1],fields[...,:3,:,:],fields[...,3,:,:]-fields[...,4,:,:]


def fits(w,fast):
    z,h,l,r=[v.mix(w,d) for d in fast]
    if z.min()<=0.:
        raise ArithmeticError('invalid resample')
    shift=np.einsum('buki,bukfiom->bukfom',h,l,optimize=True)
    y=v.normalized(r-v.normalized(shift,z),z)
    val=np.einsum('dk,bukfom->budfom',m.DESIGN,y,optimize=True)[:,:,:,None]
    p,q=[b.effects(val[...,j,:]) for j in range(2)]
    obs=b.paired(p,q)
    result=[]
    for test in b.TESTS:
        di,_,f,proj=b.test_index(*test)
        result.append(obs[:,di,0,f,proj])
    return np.stack(result,axis=1)


def reference(value):
    return np.stack([value[(...,)+b.test_index(*k)+(slice(None),)] for k in b.TESTS],axis=-2)


def verify(data,fast,result):
    n=len(data[0][0])
    rng=np.random.default_rng(81526)
    w=rng.uniform(.1,1.9,(5,n))
    w[0]=1.
    full=[b.effects(b.compress(m.fits(d,w))) for d in data]
    old=reference(b.paired(*full))
    approx=fits(w,fast)
    np.testing.assert_allclose(approx,old,atol=1.e-12)
    val,u=[reference(y) for y in result[:2]]
    np.testing.assert_allclose(approx[0],val,atol=1.e-12)
    c=rng.normal(size=(12,n))
    h=1.e-4
    y=[fits(1.+a*c*h,fast) for a in [1.,-1.,.5,-.5]]
    diff=(8.*(y[2]-y[3])-y[0]+y[1])/(6.*h)
    true=np.einsum('ng,gjk->njk',c,u)
    np.testing.assert_allclose(true,diff,atol=3.e-10)
    return abs(old-approx).max(),abs(true-diff).max()


def removal(small,u):
    n=len(u)
    w=np.ones((len(b.TESTS),2,n))
    for j in range(len(b.TESTS)):
        idx=np.argsort(u[:,j,2])
        w[j,0,idx[:5]]=0.
        w[j,1,idx[-5:]]=0.
    y=fits(w.reshape(-1,n),small)
    return np.array([y[2*j:2*j+2,j,2] for j in range(len(b.TESTS))])


def estimates(blocks,fast,result):
    val,u=[reference(y) for y in result[:2]]
    for i,(width,offset) in enumerate(s.a.GEO):
        area=s.a.merge_blocks(blocks,width,offset)
        small=tuple(group_sum(x0,area) for x0 in fast)
        du=group_sum(u,area)
        n=len(du)
        leave=fits(1.-np.eye(n),small)
        jack=leave.std(axis=0,ddof=0)*np.sqrt(n-1.)
        rng=np.random.default_rng([SEED,i])
        boots=[]
        for j in range(0,DRAWS,160):
            w=rng.multinomial(n,np.full(n,1./n),size=min(160,DRAWS-j))
            boots.append(fits(w,small))
        boots=np.concatenate(boots)
        drop=removal(small,du)
        for j,key in enumerate(b.TESTS):
            meta=dict(width=width,offset=offset,groups=n,field=key[0],design=key[1],
                      projection=key[2],seed=SEED,draws=DRAWS)
            for k,label in enumerate(b.PARTS):
                err=s.scale(du[:,j,k])
                z=boots[:,j,k]
                lo,hi=np.quantile(z,[.025,.975])
                yield 'bootstrap',dict(**meta,part=label,value=val[j,k],
                    se=err,boot_se=z.std(ddof=1),left=lo,right=hi,jack=jack[j,k],
                    minimum=leave[:,j,k].min(),maximum=leave[:,j,k].max(),
                    omit_low=drop[j,0] if k==2 else np.nan,omit_high=drop[j,1] if k==2 else np.nan)
            if key[2]=='coupling_moved':
                den=boots[:,j,0]
                ratio=boots[:,j,1]/den
                lo,hi=np.quantile(ratio,[.025,.975])
                yield 'division',dict(**meta,ratio=val[j,1]/val[j,0],
                   minimum=(leave[:,j,1]/leave[:,j,0]).min(),
                   maximum=(leave[:,j,1]/leave[:,j,0]).max(),
                   changes=np.count_nonzero(den*val[j,0]<=0.),boot_low=lo,boot_high=hi)
            if not i:
                for g,cell in enumerate(np.unique(area)):
                    yield 'influence',dict(**meta,cell=cell,observed=du[g,j,0],predicted=du[g,j,1],
                       residual=du[g,j,2],leave=leave[g,j,2])


def run():
    z,original=x.collect(read_only=True)
    blocks,data,sep=b.terms(z,original,'full')
    result=b.baseline(data)
    fast=summary(data,sep)
    err,der=verify(data,fast,result)
    print('aggregation',err,'derivative',der)
    out=dict(bootstrap=[],division=[],influence=[])
    for key,row in estimates(blocks,fast,result):
        out[key].append(dict(**row,reduction=err,derivative=der))
    a.finish(out)


if __name__=='__main__':
    run()
