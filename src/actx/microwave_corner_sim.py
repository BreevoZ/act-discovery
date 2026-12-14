"""Z54b. Common-corner invariance and its failure under selection or model errors."""
import numpy as np
from scipy.stats import norm
from .microwave_shift import h

CASES={
    'independent':dict(rho=0.),
    'allocation':dict(),
    'loss':dict(retention=.7),
    'model':dict(error=3.),
    'balanced':dict(share=.5),
    'cancellation':dict(retention=.9,error=.1*20.*.65*norm.pdf(norm.isf(.625))/.1875),
}
SIGMA=20.
SLOPE=.5
FIELDS=4096
SKIES=1024


def analytic(share=.625,rho=.65,retention=1.,error=0.):
    """Population estimands with signed image gradient and one Gaussian allocator."""
    rising=SIGMA*rho*norm.pdf(norm.isf(share))
    f=rising/share+error
    r=rising/(1.-share)+error
    q=share*retention/(share*retention+1.-share)
    return outputs(q,f,r)


def outputs(q,f,r):
    # f and r are both gradients signed by the assigned class, at the corner.
    g=q*f-(1.-q)*r
    m=2.*q-1.
    root=np.divide(g,SLOPE*m,out=np.full_like(np.asarray(g),np.nan),where=np.abs(m)>1.e-10)-15.
    return dict(share=q,corner=g,half=g-15.*m*SLOPE,favored=f/SLOPE-15.,
            other=r/SLOPE-15.,balanced=.5*(f+r)/SLOPE-15.,
            pooled=(q*f+(1.-q)*r)/SLOPE-15.,collapse=root)


def sample(seed,skies=32,size=FIELDS,share=.625,rho=.65,retention=1.,error=0.):
    rng=np.random.default_rng(seed)
    x,e=rng.normal(size=(2,skies,size))
    # Equivalent to comparing a noisy center estimate with a displaced threshold.
    favored=(rho*x+np.sqrt(1.-rho*rho)*e)>norm.isf(share)
    other=~favored
    keep=favored&(rng.random(favored.shape)<retention)
    true=SIGMA*x
    nf,nr=keep.sum(axis=1),other.sum(axis=1)
    f=(true*keep).sum(axis=1)/nf+error
    r=-(true*other).sum(axis=1)/nr+error
    z=outputs(nf/(nf+nr),f,r)
    expected=((true*(keep|other)).sum(axis=1)+error*(nf-nr))/(nf+nr)
    np.testing.assert_allclose(z['corner'],expected,atol=1.e-12)
    return z


def simulate(label):
    options=CASES[label]
    theory=analytic(**options)
    results=[sample(84092+i,**options) for i in range(SKIES//32)]
    for key,val in theory.items():
        x=np.concatenate([q[key] for q in results])
        ok=x[np.isfinite(x)]
        lo,hi=np.percentile(ok,[2.5,97.5])
        yield dict(scenario=label,term=key,sites=FIELDS,skies=len(x),finite=len(ok),expected=val,
            mean=ok.mean(),sd=ok.std(ddof=1),lo=lo,median=np.median(ok),hi=hi,
            outside=((ok< -36.)|(ok>15.)).sum() if key=='collapse' else 0)


if __name__=='__main__':
    rows=[row for label in CASES for row in simulate(label)]
    h.write('corner_simulation',rows)
    for label,settings in CASES.items():
        print(label,analytic(**settings))
