"""X4. Dense fixed-weight right ascension scan with simultaneous sign calibration."""
from time import monotonic
import numpy as np
import pandas as pd
from .planck_fourier import read,COHORTS,ORDERS,BANDS,FIELDS,evaluate
from .planck_window import OUT
from .planck_signs import merge_blocks

OFF=np.arange(1,101)/10.
DRAWS=19999
SEED=53987


def differences(h,off=OFF):
    """Positive minus negative shifts in degrees, using the imaginary Fourier coefficients."""
    return -2.*h.imag@np.sin(np.arange(h.shape[-1])[:,None]*np.deg2rad(off))


def rms(h):
    return np.sqrt((h*h).sum(axis=0))


def sign_scan(z,n,seed,chunk=400):
    """Inputs are groups x series x offsets. Compare each realization to its own series and to all."""
    B,P,N=z.shape
    u=z/rms(z)
    u=u.reshape(B,-1)
    rng=np.random.default_rng(seed)
    peak=[]
    for i in range(0,n,chunk):
        v=rng.integers(0,2,size=(min(n-i,chunk),B))*2.-1.
        w=v@u
        peak.append(np.abs(w).reshape(-1,P,N).max(axis=2))
    null=np.concatenate(peak)
    high=np.abs(z.sum(axis=0))/rms(z)
    bytype=np.column_stack([np.searchsorted(np.sort(x),v,side='left') for x,v in zip(null.T,high)]).T
    full=np.searchsorted(np.sort(null.max(axis=1)),high,side='left')
    return (n+1.-bytype)/(n+1.),(n+1.-full)/(n+1.),np.quantile(null.max(axis=1),.95)


def collect():
    data=[]
    rows=[]
    for key,area in [('main','distant')]+[(k,'joint') for k in COHORTS]:
        b,h,_=read(key,area)
        f=FIELDS if area=='joint' else FIELDS[:1]
        for i,order in enumerate(ORDERS):
            for j,k in enumerate(f):
                for m,band in enumerate(BANDS):
                    y=h[:,i,j,m]
                    v=differences(y)
                    q=evaluate(y.sum(axis=0),OFF)
                    r=evaluate(y.sum(axis=0),-OFF)
                    np.testing.assert_allclose(v.sum(axis=0),q-r,atol=1.e-12)
                    rows.extend(dict(sample=key,area=area,ordering=order,field=k,band=band,offset=d,east=t,west=s)
                                for t,s,d in zip(q,r,OFF))
                    data.append(pd.DataFrame(v,index=b))
    s=pd.DataFrame(rows)
    qq=pd.concat(data,axis=1).fillna(0.)
    return s,qq.index.values,qq.values.reshape(len(qq),len(data),-1)


def summarize(z):
    h=z.sum(axis=0)
    s=rms(z)
    return h.ravel(),s.ravel(),(h/s).ravel()


def run():
    t=monotonic()
    full,b,z=collect()
    print(z.shape,round(monotonic()-t,1),flush=True)
    full['value'],full['scale'],full['t']=summarize(z)
    one,many,th=sign_scan(z,DRAWS,SEED)
    full=full.assign(p_lag=one.ravel(),p_full=many.ravel(),critical=th,seed=SEED,draws=DRAWS)
    elapsed=round(monotonic()-t,1)
    print('maxima',elapsed,flush=True)
    print(full.nlargest(4,'t').round(5).to_string(index=False))
    print(full.nsmallest(4,'t').round(5).to_string(index=False))
    full.to_csv(OUT/'pr4_lags.csv',index=False,float_format='%.12g')
    rows=[]
    f=full[full.offset==4.].copy()
    for width,off in [(6.,0.),(12.,0.),(12.,6.),(18.,0.),(24.,0.),(24.,12.)]:
        h=merge_blocks(b,width,off)
        u=pd.DataFrame(z[:,:,39],index=h).groupby(level=0).sum().values
        m,s,r=summarize(u)
        np.testing.assert_allclose(m,f.value.values,atol=1.e-12)
        rows.append(f[['sample','area','ordering','field','band']].assign(width=width,offset=off,
            value=m,scale=s,t=r,effective=(u**2).sum(axis=0)**2/(u**4).sum(axis=0),
            min_omit=m-u.max(axis=0),max_omit=m-u.min(axis=0)))
    pd.concat(rows).to_csv(OUT/'pr4_lag4.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
