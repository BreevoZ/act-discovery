"""S. One-sided radial number intercepts and spatial covariance."""
import numpy as np
from scipy.stats import t
from .measure import sky_blocks
from .radial_filter import kernel
from .mark_stats import sums


def separated(z,ref):
    return abs(z-ref)/(1.+ref)


def masks(a,p):
    i=p['i']
    u=abs(p['u'])
    v=separated(p['z'],a.ref.values[i])
    return dict(primary=u<.05,negative=u>=.08,all=np.ones(len(i),bool),tight=v<.005,
                adjacent=(v>=.005)&(v<.01),separated=(v>=.01)&(v<.05),
                remote=v>=.08,front=(v>=.01)&(v<.05)&(p['z']<a.ref.values[i]),
                back=(v>=.01)&(v<.05)&(p['z']>=a.ref.values[i]),
                precise=v<.05)


def weights(p,variant='data'):
    t=p['totals']
    g=p['g']
    if variant=='raw':
        return (g==0).astype(float)
    if variant=='deep':
        return p['w']*(g==0)*p['high']
    if variant=='no_imaging':
        return p['unweighted_sys']*(g==0)
    if variant=='random':
        return p['w']*(g==1)*(t[0,1]/t[1,1])
    if variant=='net':
        return weights(p)-weights(p,'random')
    if variant=='data':
        return p['w']*(g==0)
    raise ValueError(variant)


def intercepts(n,i,x,w,h=.2,edge=1.,order=1,donut=0.):
    """Return the two local intercepts, per target. Radius density in the supplied coordinate."""
    if not (h>donut>=0 and edge>h and order in (0,1,2)):
        raise ValueError('Bad boundary window')
    d=abs(x-edge)
    use=(d<h)&(d>=donut)
    idx=i[use].astype(np.int64)
    y=(x[use]>edge).astype(np.int64)
    r=d[use]
    if order==1 and donut==0.:
        k=kernel(r,h)
    else:
        # Minimum-variance polynomial reproducing weights for an equally spaced coordinate.
        power=np.add.outer(np.arange(order+1),np.arange(order+1))+1
        H=(1.-(donut/h)**power)/power
        b=np.linalg.inv(H)[0]
        k=np.polynomial.polynomial.polyval(r/h,b)/h
    return np.bincount(2*idx+y,weights=w[use]*k,minlength=2*n).reshape(n,2)


def apply(p,bins,variant='data',**kw):
    w=weights(p,variant)
    use=bins&(w!=0.)
    return intercepts(p['n'],p['i'][use],p['x'][use],w[use],**kw)


def analyze(a,q,keep,width=6.,offset=0.):
    """Score at each geographic cell for a mean and arbitrary matrix of actual marks."""
    k=np.flatnonzero(keep)
    cells,b=np.unique(sky_blocks(a.ra.values[k],a.dec.values[k],width,offset),return_inverse=True)
    b=b.ravel()
    data=q[k]
    n=len(cells)
    avg=data.mean(axis=0)
    points=sums(b,data-avg)/len(data)
    cov=points.T@points*n/(n-1)
    return dict(avg=avg,score=points,cov=cov,blocks=n,cell=cells,n=len(k),count=np.bincount(b))


def result(v,l):
    w=np.array(l)
    d=v['avg']@w
    se=np.sqrt(w@v['cov']@w)
    stat=d/se if se>0. else np.nan
    n=v['blocks']
    p=2*t.sf(abs(stat),n-1)
    r=t.ppf(.975,n-1)*se
    s=v['score']@w
    frac=s**2/(s@s) if s@s>0. else np.full(len(s),np.nan)
    return dict(estimate=d,se=se,lo=d-r,hi=d+r,t=stat,p=p,max_frac=frac.max(),effective=1./(frac@frac))


def contrast(a,q,keep,**kw):
    v=analyze(a,q,keep,**kw)
    return dict(n=v['n'],blocks=v['blocks'],inside=v['avg'][0],outside=v['avg'][1],
                inside_se=np.sqrt(v['cov'][0,0]),outside_se=np.sqrt(v['cov'][1,1]),**result(v,[1.,-1.]))
