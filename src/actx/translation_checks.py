"""Z39. Joint bootstrap and a reduced form using exact local reference balance."""
import numpy as np
from . import translation_stats as a
from .inference import group_sum
from .ratios import fieller

m,s=a.m,a.s
DRAWS=4999
SEED=861322
MORE=['matched','clean','other','excess12']
DIAGS=['total','coupling','same']


def reduce(data):
    """Keep only near less far and the within-stratum difference on the shared denominator."""
    n,h,l,x,c=data
    np.testing.assert_allclose(n[:,:,1],n[:,:,2],rtol=1.e-10,atol=2.e-9)
    optical=h[:,:,1:,0]-h[:,:,1:,1]
    def difference(v):
        y=v[:,:,:,0]-v[:,:,:,1]
        return y[:,:,2]-y[:,:,1]
    return n[:,:,2],optical,l[:,:,1:],difference(x),difference(c)


def selection(area):
    fields=MORE+(['xmatch','xother'] if area=='west' else [])
    names=[(f,k) for f in fields for k in DIAGS if k=='total' or f in a.t.FIELDS]
    return names


def summarize(y,names):
    """Input ends in gate and field x tag (flattened), followed by optical terms."""
    values=[]
    for field,proj in names:
        j=m.column(field)
        if proj=='total':
            v=y[...,j]
        else:
            mat=y[...,j+1:j+1+m.SHIFTS]
            if proj=='same':
                v=np.diagonal(mat,axis1=-2,axis2=-1)
            else:
                v=np.einsum('uij,...ij->...u',m.D,mat)
        values.append(v)
    return np.stack(values,axis=-2)


def fits(w,data,names):
    z,h,l,x,c=[m.v.mix(w,v) for v in data]
    if z.min()<=0.:
        raise ArithmeticError('zero resample')
    bias=np.einsum('buhi,buhfvi->buhfv',h,l)
    norm=z[...,None,None]
    cluster=(x-(bias[:,:,1]-bias[:,:,0])/norm)/norm
    total=np.concatenate([cluster.reshape(len(z),m.SHIFTS,-1),c/z[...,None]],axis=-1)
    return summarize(total,names)


def pack(raw,area):
    names=selection(area)
    data=m.parts(raw)
    point,u=[summarize(y[..., :,5,2,:],names) for y in m.estimate(data)]
    short=reduce(data)
    n=len(u)
    rng=np.random.default_rng(551810)
    weights=rng.uniform(.1,2.,(5,n))
    weights[0]=1.
    baseline=summarize(m.fits(data,weights)[:,:,5,2,:],names)
    reduced=fits(weights,short,names)
    np.testing.assert_allclose(baseline,reduced,atol=3.e-12,rtol=1.e-10)
    return names,short,point,u,float(abs(baseline-reduced).max())


def effect(x):
    return x@np.stack([m.EFFECT[k] for k in ['zero','moved','extra']]).T


def remove(short,names,score):
    # Jointly remove the most extreme cells for each of the prechosen comparisons.
    n=len(score)
    results={}
    use=[]
    for key,proj,eff in m.TESTS:
        j=names.index((key,proj))
        term=score[:,j]@m.EFFECT[eff]
        for sign in [1.,-1.]:
            idx=np.argsort(sign*term)[:min(5,n-2)]
            w=np.ones(n)
            w[idx]=0.
            use.append((j,eff,sign,w))
    changes=fits(np.stack([x[-1] for x in use]),short,names)
    for i,(j,eff,sign,_) in enumerate(use):
        results[(j,eff,sign)]=changes[i,j]@m.EFFECT[eff]
    return results


def interval(point,scores):
    """Ratio of the mean translated response to the response at the true position."""
    r=point[:2][::-1]
    z=scores[:,1::-1]
    cov=(z.T@z)*(len(z)/(len(z)-1.))
    kind,lo,hi=fieller(*r,cov,len(z))
    return dict(moved=r[0],zero=r[1],ratio=r[0]/r[1] if r[1] else np.nan,
                interval=kind,left=lo,right=hi)


def analyze(area,b,raw):
    names,data,point,score,err=pack(raw,area)
    value=effect(point)
    for j,(width,offset) in enumerate(s.a.GEO):
        labels=s.a.merge_blocks(b,width,offset)
        short=tuple(group_sum(v,labels) for v in data)
        du=group_sum(score,labels)
        n=len(du)
        delta=effect(du)
        sd=s.scale(delta)
        failed=remove(short,names,du)
        leave=effect(fits(1.-np.eye(n),short,names))
        jack=np.linalg.norm(leave-leave.mean(axis=0),axis=0)*np.sqrt((n-1.)/n)
        rng=np.random.default_rng([SEED,j])
        pieces=[]
        for start in range(0,DRAWS,256):
            w=rng.multinomial(n,np.full(n,1./n),size=min(256,DRAWS-start))
            pieces.append(effect(fits(w,short,names)))
        y=np.concatenate(pieces)
        boot=y.std(axis=0,ddof=1)
        left,right=np.quantile(y,[.025,.975],axis=0)
        print('translations',area,width,offset,n,'coupling',boot[1].round(6),flush=True)
        for i,(key,proj) in enumerate(names):
            desc=dict(area=area,field=key,projection=proj,width=width,offset=offset,groups=n)
            if proj in ['same','coupling'] and key in ['matched','clean','xmatch']:
                yield 'ratios',dict(**desc,**interval(value[i],delta[:,i]))
            for k,term in enumerate(['zero','moved','extra']):
                meta=dict(**desc,effect=term)
                adhoc={}
                if (key,proj,term) in m.TESTS and n>6:
                    adhoc=dict(drop_low=failed[i,term,1.],drop_high=failed[i,term,-1.])
                yield 'bootstrap',dict(**meta,value=value[i,k],se=sd[i,k],jackknife=jack[i,k],
                    minimum=leave[:,i,k].min(),maximum=leave[:,i,k].max(),
                    seed=SEED,draws=len(y),boot_se=boot[i,k],left=left[i,k],right=right[i,k],
                    reduction_error=err,**adhoc)
                if (key,proj,term) in m.TESTS and j==0 and area=='full':
                    for h,cell in enumerate(np.unique(labels)):
                        yield 'influence',dict(**meta,cell=cell,score=delta[h,i,k],leave=leave[h,i,k])


def run():
    z,_=a.ex.collect(read_only=True)
    out=dict(bootstrap=[],ratios=[],influence=[])
    for area in a.t.CAPS:
        b,raw=m.select(z,area)
        for k,v in analyze(area,b,raw):
            out[k].append(v)
    a.finish(out)


if __name__=='__main__':
    run()
