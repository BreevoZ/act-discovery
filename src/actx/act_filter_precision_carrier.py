"""Z125b. Integer phase rotations for finite ACT band witnesses."""
from contextlib import ExitStack
from dataclasses import dataclass
from math import isqrt
import numpy as np
from . import act_filter_precision_band as b
k,z,a,im=b.k,b.z,b.a,b.im
ORDERS=np.arange(3,13)
PERIOD=24
WIDTH=1400


def phase(bits=96):
    """Cosines at multiples of 15 degrees. Error below two integer units per coordinate."""
    if not 32<=bits<=126:
        raise ValueError('phase precision')
    c=1<<bits
    p,q,r=[isqrt(d*c*c) for d in (2,3,6)]
    first=[c,(r+p)//4,q//2,p//2,c//2,(r-p)//4,0]
    values=first+[-x for x in first[5::-1]]
    return np.asarray(values[:-1]+[-v for v in values[:-1]],dtype=object)


@dataclass
class Carrier:
    value:np.ndarray
    uncertainty:np.ndarray
    radius:np.ndarray
    leakage:int
    norm:int
    order:np.ndarray

    def margin(self,rounds=1):
        if not isinstance(rounds,int) or rounds<0:
            raise ValueError('rounding multiplicity')
        return self.value-self.uncertainty[:,None]-rounds*self.radius[:,None]-self.leakage

    def lower(self,rounds=1):
        return np.asarray(np.maximum(0,self.margin(rounds))/self.norm,dtype=float)


def apply(ker,ints,cap,bits=96):
    """Integer lower modulus less a phase error on actual samples.

    Both physical terms (model and rounding) use the exact unit-modulus carrier.
    The ideal response is only probed for L <= C - WIDTH.
    """
    y,e=ints
    if (y.dtype!=object or e.dtype!=object or y.ndim!=2 or e.shape!=y.shape or
        y.shape[1]!=len(ker.w) or ker.ell!=21600-WIDTH or not isinstance(cap,int) or cap<1):
        raise ValueError('carrier inputs')
    taper=np.asarray([abs(x) for x in ker.w],dtype=object)
    if not np.array_equal(taper*np.where(np.arange(-ker.m,ker.m+1)%2,-1,1),
                          np.array(ker.w,dtype=object)):
        raise ArithmeticError('alternating signs')
    n=1<<bits
    ph=phase(bits)
    index=np.outer(np.arange(PERIOD)-ker.m,ORDERS)%PERIOD
    # First modulate a positive taper by the exact 24-point phase classes.
    pack=np.stack([y[:,j::PERIOD]@taper[j::PERIOD] for j in range(PERIOD)],axis=1)
    re=pack@ph[index]
    im0=pack@ph[(index+6)%PERIOD]
    rad=np.frompyfunc(isqrt,1,1)(re**2+im0**2)
    # The coordinate errors are each < 2. The phasor error is < 3 units.
    penalty=3*(abs(y)@taper)
    return Carrier(rad,penalty,n*(e@taper),ker.leak*cap*n,k.UNIT*ker.norm*n,1800*ORDERS)


def validate(ker):
    """Rounded low modes, perturbed samples and independent floating transforms."""
    j=np.arange(-ker.m,ker.m+1)
    x=j*(np.pi/21600.)
    freqs=1800*ORDERS
    # Every frequency in the low signal fits every model probed.
    low=.015+.008*np.cos(x*3950.)+.03*np.sin(x*4000.+.123)
    y=low[None,:]+2.**-15*np.cos(freqs[:,None]*x+.42)
    raw=np.vstack([low,low*.01,y]).astype(np.float32)
    ints=k.scaled(raw)
    obs=apply(ker,ints,1)
    initial=obs.lower()
    if initial[:2].any() or np.any(np.diag(initial[2:])<1.e-5) or initial.max()>2.**-15:
        raise ArithmeticError('modulated injected signal')
    p=np.asarray([abs(w)/ker.norm for w in ker.w])
    ref=abs((raw.astype(float)*p)@np.exp(-1j*np.outer(x,freqs)))
    change=np.max(abs(ref-np.asarray(obs.value/obs.norm,float)))
    if change>1.e-13:
        raise ArithmeticError('frequency verification')
    return change


def details(meta,x,y,raw):
    n,layer=meta['n'],meta['layer']
    cap=b.units(layer)
    kern=k.make(n//2-1,21600-WIDTH)
    ints=k.scaled(raw)
    result=apply(kern,ints,cap)
    lower=result.lower()
    base=kern.evidence(ints,cap)
    np.testing.assert_array_equal(result.value[:,-1],abs(base.value)*(1<<96))
    np.testing.assert_array_equal(result.radius,base.rounding*(1<<96))
    alt=k.make(kern.m,kern.ell,80)
    check=apply(alt,ints,cap,bits=74)
    flip=(result.margin()>0)!=(check.margin()>0)
    delta=abs(check.lower()-lower)
    initial=b.DEFAULT[layer]
    levels=result.order-WIDTH
    scale=np.sqrt(np.mean(raw.astype(float)**2))
    rows=[]
    joint=[]
    exact=[]
    counts=[]
    for j,l in enumerate(levels):
        if l<initial:
            continue
        v=lower[:,j]
        key=dict(**meta,ell=l,carrier=result.order[j],edge=initial,cap=cap,
                 main=int(n==512 and layer=='triple' and l==4000))
        share=(result.margin()[:,j]>0)
        ratios=np.asarray((result.value[:,j]-result.uncertainty-result.leakage)/result.radius,float)
        rows.append(dict(**key,strips=len(v),positive=share.sum(),fraction=share.mean(),
                q25=np.quantile(v,.25),median=np.median(v),q75=np.quantile(v,.75),peak=v.max(),
                level=scale,rel=np.median(v)/scale,gap_ratio=np.median(ratios),
                band=result.leakage/result.norm,phase=max(result.uncertainty)/result.norm,
                alt_error=delta[:,j].max(),changed=flip[:,j].sum()))
        vals=lower[:,j:].max(axis=1)
        joint.append(dict(**key,strips=len(v),carriers=len(levels)-j,positive=np.sum(vals>0.),
                          fraction=np.mean(vals>0.),median=np.median(vals),peak=vals.max(),
                          relative=np.median(vals)/scale))
        i=v.argmax()
        budget=result.uncertainty[i]+result.leakage+result.radius[i]
        exact.append(dict(**key,x=x[i,0],y=y[i,0],digest=b.digest(raw[i]),peak=v[i],
                     modulus=str(result.value[i,j]),penalty=str(result.uncertainty[i]),
                     radius=str(result.radius[i]),leakage=str(result.leakage),
                     gap=str(result.value[i,j]-budget),scale=str(result.norm)))
    for s in b.COUNTS:
        v=result.lower(s)
        j=np.searchsorted(levels,initial)
        jointv=v[:,j:].max(axis=1)
        counts.append(dict(**meta,edge=initial,closest=levels[j],rounds=s,strips=len(raw),
             nearest=np.mean(v[:,j]>0),near_median=np.median(v[:,j]),anywhere=np.mean(jointv>0),
             joint_median=np.median(jointv),peak=jointv.max()))
    return rows,joint,exact,counts


def run():
    a.pr.check_inputs(a.z.a.e.FILES+a.MAPS)
    results={key:[] for key in ('carrier','wide','examples','stress')}
    with ExitStack() as stack:
        masks,maps=im.images(stack)
        for n in k.LENGTHS:
            print(n,'synthetic validation',validate(k.make(n//2-1,21600-WIDTH)),flush=True)
            for area in z.DEC:
                for direction in z.DIRECTIONS:
                    x,y,tab=b.support(masks,maps,area,direction,n)
                    for i,layer in enumerate(a.MAPS):
                        meta=dict(area=area,direction=direction,layer=layer,n=n)
                        runset=details(meta,x,y,tab[:,i])
                        for key,rows in zip(results,runset,strict=True):
                            results[key].extend(rows)
                        one=runset[0][0]
                        if layer=='triple':
                            print(area,direction,n,one['positive'],one['strips'],one['median'],flush=True)
    for key,data in results.items():
        a.write('precision_'+key,data)


if __name__=='__main__':
    run()
