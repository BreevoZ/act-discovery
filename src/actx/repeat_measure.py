"""W4b. Evaluate held-out radial contrasts, confirming exact covariance against the forecast."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
from .repeat_forecast import sample,SAMPLES,path,WEIGHT,SCALES,points,atomic
from .dual_fields import native,accumulate,rejected,Projection,combine,BINS,REMOTE,DISTANT,Radial,FILTERS


def measure(p):
    x=p.copy()
    x[:,4]/=x[:,4].mean()
    x[:,5]=1.
    D,_,hist,m=accumulate(x,cuts=BINS[1:-1],min_z=REMOTE[0])
    P=Projection(D,rejected(x[:,:3],None))
    y=[]
    diag=[]
    checks=[]
    for j in range(2):
        q=Radial(x[:,3],None,x[:,4+j],None,REMOTE,DISTANT)
        t,var,error=combine(P,q,hist[...,j],m[...,j])
        y.append(t[:,0])
        diag.append(var[:,0])
        checks.append(error)
    return np.stack(y),np.stack(diag),np.stack(checks)


def load(tag,part='forecast'):
    with np.load(path(tag,part)) as f:
        np.testing.assert_equal(WEIGHT,f['weights'])
        np.testing.assert_equal(SCALES,f['scales'])
        return {k:f[k] for k in f.files}


def run(tag,workers=5):
    start=monotonic()
    native()
    f=load(tag)
    d,g,b=sample(tag)
    np.testing.assert_equal(b,f['before'])
    blocks=f['block']
    p=points(d)
    np.testing.assert_equal([len(g[k]) for k in blocks],f['n'])
    def work(b):
        return measure(p[g[b]])
    values=[]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for k,(y,v,e) in enumerate(pool.map(work,blocks)):
            if not np.isfinite(y).all():
                raise ValueError('Nonfinite data')
            np.testing.assert_allclose(v,f['V'][k].diagonal(axis1=-2,axis2=-1),rtol=1.e-10)
            values.append((y,e))
            if k==0 or (k+1)%75==0:
                print(tag,k+1,round(monotonic()-start,1),flush=True)
    t,error=map(np.asarray,zip(*values))
    atomic(path(tag,'scores'),block=blocks,n=f['n'],signal=t,error=error,scales=SCALES,weights=WEIGHT)
    print(tag,len(t),np.max(error,axis=(0,1)),round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    for tag in SAMPLES:
        run(tag)

