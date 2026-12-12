"""W4b. Predict three survey responses before examining any angular–redshift pairing."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from .conditional_data import spectra,cells,OUT,FOLDER
from .proximity import points
from .response_grid import atomic,native,sweep,dims,DS,DT,SCALES
from .response_predict import prediction

# Both limits are strict. Samples are disjoint in measured z from the W3f two-tracer DESI range.
SAMPLES=dict(lrg=(.4,.8,2.),elg=(1.1,1.6,1.2),cmass=(.43,.70,2.))
WEIGHT=['catalog','unit']


def sample(tag):
    lo,hi,_=SAMPLES[tag]
    c=spectra(tag)
    d=c[(c.z>lo)&(c.z<hi)].copy().reset_index(drop=True)
    d['region']=cells(d)
    d['balanced']=d.w
    d['raw']=1.
    groups=d.groupby('region').indices
    blocks=np.array([b for b,k in sorted(groups.items()) if len(k)>=500])
    return d,groups,blocks


def path(tag,part='forecast'):
    return FOLDER/f'repeat_{tag}_{part}.npz'


def models(x,b):
    return dict(no_velocity=x[...,0]*b*b,linear=x@np.array([b*b,b,b,1.]))


def metric(terms,V,b):
    """Cell weights on the four contrasts, omitting the linearly dependent total."""
    f=models(terms,b)
    delta=f['linear']-f['no_velocity']
    c=np.linalg.solve(V,delta[...,None])[...,0]
    info=(delta*c).sum(axis=-1)
    if not (info>0.).all():
        raise ValueError('Nonpositive cell information')
    return f,c,info


def run(tag,workers=5):
    start=monotonic()
    native()
    d,g,blocks=sample(tag)
    limits=SAMPLES[tag][:2]
    b=SAMPLES[tag][2]
    offset,nt,ns=dims(limits)
    obs=points(d)
    def work(h):
        p=obs[g[h]].copy()
        p[:,4]/=p[:,4].mean()
        try:
            return sweep(p,None,limits,full_covariance=True)
        except ValueError as exc:
            if str(exc) in ['Unsupported angular contrast','Unsupported radial contrast']:
                print(tag,h,str(exc),flush=True)
                return None
            raise
    first=[]
    L=np.zeros((len(blocks),ns,nt,2))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for k,value in enumerate(pool.map(work,blocks)):
            if value is None:
                continue
            h,l,cov,err=value
            loc=g[blocks[k]]
            L[len(first)]=l[0]
            first.append([blocks[k],len(loc),d.north.values[loc].mean(),h,cov,err])
            if k==0 or (k+1)%75==0:
                print(tag,k+1,len(first),round(monotonic()-start,1),flush=True)
    selected,N,north,H,V,error=map(np.asarray,zip(*first))
    L=L[:len(first)]
    sep,mid=np.nonzero((L!=0.).any(axis=(0,3)))
    window=dict(angular=H,radial=L[:,sep,mid,:],midpoint=(mid+offset+.5)/DT,gap=(sep+.5)/DS)
    y=prediction(window)
    coarse=prediction(window,resolution='coarse')
    atomic(path(tag),total=len(d),eligible=sum(len(g[k]) for k in blocks),before=blocks,
           block=selected,n=N,north=north,basis=y,V=V,errors=error,scales=SCALES,weights=WEIGHT)
    print(tag,len(selected),N.sum(),error.max(axis=0),round(monotonic()-start,1),flush=True)
    for j,name in enumerate(WEIGHT):
        f,c,info=metric(y[:,j,1:],V[:,j,1:,1:],b)
        v=models(coarse[:,j,1:],b)['linear']
        delta=abs(v-f['linear']).max()
        w=info/info.sum()
        u=(c*f['no_velocity']).sum()/info.sum()
        yield dict(sample=tag,weight=name,all=len(d),before=len(blocks),groups=len(N),n=N.sum(),
                   lost=len(blocks)-len(N),null_se=1./np.sqrt(info.sum()),n_effective=1./(w@w),
                   max_share=w.max(),small_share=w[N<1000].sum(),zero=-u,
                   signal=1.+u,coarse_change=delta,angle_error=error[:,0].max(),radial_error=error[:,1].max(),
                   **{name+'_'+k:val for k,X in f.items() for name,val in zip(SCALES[1:],w@X)})


if __name__=='__main__':
    rows=[r for t in SAMPLES for r in run(t)]
    frame=pd.DataFrame(rows)
    frame.to_csv(OUT/'repeat_forecast.csv',index=False,float_format='%.12g')
    print(frame.round(6).to_string(index=False))

