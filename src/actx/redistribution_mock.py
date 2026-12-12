"""Direct forward integral for a tracer changing the radius used as the horizontal scale."""
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss
from .redistribution import RINGS,ALT,volume,change,dip,OUT
from .radial_filter import kernel


def population(variant,order=96):
    v,w=leggauss(order)
    size=.60+.165*v
    p=np.exp(-.5*((size-.611)/.071)**2)*w
    p/=p.sum()
    # Effective p is joint with a tracer in the original, unscaled field.
    a0=np.repeat(size,2)
    wt=np.repeat(p,2)*np.tile([.30,.70],len(p))
    responding=np.arange(len(a0))%2
    kick={'fixed':0.,'decrement':-.049}.get(variant,.049)
    a1=a0+kick*responding
    return wt,a0,a1


def forward(variant='stable',rings=RINGS,h=.1):
    """Count using actual post-transition coordinates in each trial ring, before any estimation."""
    weight,a0,a1=population(variant)
    q,w=leggauss(20)
    counts=np.zeros(len(rings))
    predicted=np.zeros(len(rings))
    step=0.
    for a,inside in [(a0,False),(a1,True)]:
        # Conditional intensity per unit R/r1 in an arbitrary normalization.
        def density(r):
            f=r.copy()
            if variant=='affine':
                f*=1.+.4*(r-1.)
            if variant=='curved':
                f*=1.+1.5*(r-1.)**2
            if variant=='skew' and inside:
                f*=1.+.65*(r-1.)
            if variant=='mask':
                f*=1.-.24*np.exp(-.5*((r-.86)/.073)**2)
            if variant=='second':
                f*=1.-.17*np.exp(-.5*((r/a[:,None]-1.48)/.11)**2)
            if variant=='promotion' and inside:
                f*=1.+2.*(a>a0)[:,None]
            if variant=='reject' and inside:
                f*=1.-.24*(a>.72)[:,None]
            return f
        for i,(l,u) in enumerate(rings):
            # Restrict the true separation before measuring x using the appropriate reported scale.
            low,high=l*a,u*a
            if inside:
                high=np.minimum(high,1.)
            else:
                low=np.maximum(low,1.)
            width=np.maximum(high-low,0.)
            points=low[:,None]+.5*width[:,None]*(1.+q)
            per=.5*width*(density(points)@w)
            counts[i]+=(weight@per)/volume(l,u)
        z=(1.+q)*h/2.
        sign=1. if inside else -1.
        b=np.broadcast_to(1.-sign*z,(len(weight),len(q)))
        j=sign*(density(b)@(w*kernel(z,h)))*h/2.
        predicted+=(weight*j)@change(a,rings)
        step+=weight@j
    c=dip(rings)
    return dict(scenario=variant,h=h,step=step,observed=counts@c,expected=predicted@c,
                residual=(counts-predicted)@c,**dict(zip(['left','center','right'],counts)))


if __name__=='__main__':
    sims=[]
    for kind,rings in [('base',RINGS),('alternative',ALT)]:
        for v in ['fixed','stable','decrement','promotion','reject','affine','curved','skew','mask','second']:
            for h in [.1,.05,.15]:
                sims.append(dict(rings=kind,**forward(v,rings,h)))
    df=pd.DataFrame(sims)
    print(df[(df.h==.1)&(df.rings=='base')].round(5).to_string(index=False))
    df.to_csv(OUT/'redistribution_mock.csv',index=False,float_format='%.12g')
