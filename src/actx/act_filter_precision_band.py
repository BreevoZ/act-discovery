"""Z125. Integer angular witnesses on the original clean ACT coordinate strips."""
from contextlib import ExitStack
from hashlib import sha256
import numpy as np
from . import act_filter_precision_kernel as k

z,a,im=k.z,k.a,k.z.im
DEFAULT=dict(y4=17000,tsznull=17000,cib4=11000,triple=4000)
COUNTS=(1,2,8,32,128,512,2048)


def support(masks,maps,area,direction,n):
    x,y,clean,_=z.strips(area,direction,n)
    ok,t=z.sample(masks,maps,x,y,clean)
    table=a.pd.read_csv(a.ROOT/'results'/'act_filter_strips_tail.csv')
    earlier=table[(table.area==area)&(table.direction==direction)&(table.n==n)]
    if len(earlier)<4 or not (earlier.strips==len(t)).all():
        raise ValueError('different ACT region')
    x,y=x[ok,1:],y[ok,1:]
    for i,layer in enumerate(maps):
        # Preserve the original binary32 samples, including their exact exponent.
        if layer.dtype.kind!='f' or layer.dtype.itemsize!=4:
            raise ValueError('image type')
        np.testing.assert_array_equal(layer[y,x],t[:,i,1:])
    return x,y,t[:,:,1:]


def independent(raw,ker,cap):
    """One direct integer check using a different path from IEEE-754 bits."""
    v=e=0
    for j,sample in enumerate(raw):
        val=float(sample)
        radius=.5*(float(np.nextafter(np.float32(abs(val)),np.float32(np.inf)))-abs(val))
        v+=int(val*k.UNIT)*ker.w[j]
        e+=int(radius*k.UNIT)*abs(ker.w[j])
    return v,e,cap*ker.leak


def digest(x):
    return sha256(np.asarray(x,dtype='>f4').tobytes()).hexdigest()


def units(layer):
    # The actual y samples are dimensionless. The blackbody samples are in microkelvin.
    return 1000000 if layer=='tsznull' else 1


def compare(meta,x,y,raw,ell,ints):
    n=meta['n']
    layer=meta['layer']
    ker=k.make(n//2-1,ell)
    cap=units(layer)
    primary=layer=='triple' and n==512 and ell==4000
    key=dict(**meta,ell=ell,main=int(primary),edge=DEFAULT[layer],cap=cap)
    e=ker.evidence(ints,cap)
    slack=e.slack()
    ids=np.nonzero(slack>0)[0]
    i=int(np.argmax(slack))
    lower=e.residual()
    value=np.array([abs(x)/e.scale for x in e.value])
    budget=np.array([x/e.scale for x in e.rounding])
    rounding=budget.mean()
    level=np.sqrt(np.mean(raw.astype(float)**2))
    shift=abs(e.value)-e.band
    factor=np.array([max(0,s)/b for s,b in zip(shift,e.rounding,strict=True)])
    prev=independent(raw[i],ker,cap)
    if prev!=(e.value[i],e.rounding[i],e.band):
        raise ArithmeticError('integer witness')
    # Precision change on all primary strips and eight distributed examples per diagnostic.
    take=np.arange(len(raw)) if primary else np.unique(np.r_[i,np.linspace(0,len(raw)-1,8,dtype=int)])
    alt=k.make(ker.m,ell,80)
    other=alt.evidence((ints[0][take],ints[1][take]),cap)
    flip=np.count_nonzero((other.slack()>0)!=(slack[take]>0))
    delta=np.max(abs(other.residual()-lower[take]))
    base=dict(**key,strips=len(slack),positive=len(ids),fraction=len(ids)/len(slack),
        q25=np.quantile(lower,.25),median=np.median(lower),q75=np.quantile(lower,.75),
        peak=lower[i],mean_signal=value.mean(),band=e.band/e.scale,radius=rounding,
        median_ratio=np.median(factor),peak_ratio=factor.max(),rms=level,
        median_rel=np.median(lower)/level,peak_rel=lower[i]/level,
        alternate=len(take),changed=flip,delta=delta)
    checks=[dict(**key,multiple=j,count=int((e.slack(j)>0).sum()),
              frac=np.mean(e.slack(j)>0),median=np.median(e.residual(j))) for j in COUNTS]
    def record(j):
        return dict(**key,x=int(x[j,0]),y=int(y[j,0]),samples=len(raw[j]),
                    digest=digest(raw[j]),positive=int(slack[j]>0),lower=lower[j],
                    observed=value[j],error=budget[j],ratio=factor[j])
    best=dict(**record(i),**e.one(i))
    details=[record(j) for j in range(len(raw))] if primary else []
    return base,checks,best,details


def run():
    a.pr.check_inputs(a.z.a.e.FILES+a.MAPS)
    rows=[]
    checks=[]
    cases=[]
    detail=[]
    with ExitStack() as stack:
        masks,maps=im.images(stack)
        for n in k.LENGTHS:
            for area in z.DEC:
                for direction in z.DIRECTIONS:
                    x,y,tab=support(masks,maps,area,direction,n)
                    for i,layer in enumerate(a.MAPS):
                        meta=dict(area=area,direction=direction,n=n,layer=layer)
                        raw=tab[:,i]
                        ints=k.scaled(raw)
                        for ell in k.EDGES:
                            if ell<DEFAULT[layer]:
                                continue
                            base,stress,best,extra=compare(meta,x,y,raw,ell,ints)
                            rows.append(base)
                            checks+=stress
                            cases.append(best)
                            detail+=extra
                            if ell==DEFAULT[layer]:
                                print(area,direction,n,layer,base['positive'],len(raw),
                                      base['median'],base['peak'],flush=True)
    if len(detail)!=2205:
        raise ArithmeticError('original strip counts')
    a.write('precision_band',rows)
    a.write('precision_rounds',checks)
    a.write('precision_cases',cases)
    a.write('precision_strips',detail)


if __name__=='__main__':
    run()
