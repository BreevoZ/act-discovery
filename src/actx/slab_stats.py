"""W4d. Inference against the exact lattice predictions and paired shifts."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .slab_runs import path,identity,REFERENCE,TRIALS,MODELS
from .edge_classes import SCALES
from .tracer_pair import OUT
from .inference import holm


def projection(f):
    exact=f['exact'].mean(axis=0)
    V=f['variance'].mean(axis=0)
    d=exact[1]-exact[0]
    c=np.linalg.solve(V,d)
    return c/(c@d)


def read(tag):
    with np.load(path(tag)) as f:
        if str(f['identity'])!=identity(tag) or f['done']!=TRIALS:
            raise ValueError(f'Incomplete or changed {tag} simulations')
        return {k:f[k] for k in f.files}


def analyze(tag,f):
    n=len(f['data'])
    assert n==TRIALS and np.isfinite(f['data']).all()
    h=projection(f)
    E=f['exact']
    first=f['linear']
    y=f['data'][:,:,3:7]
    A=y@h-E[:,0].mean(axis=0)@h
    V=f['variance'].mean(axis=0)
    null_sd=np.sqrt(h@V@h)
    for j,k in enumerate(SCALES[1:]):
        yield 'design',dict(sample=tag,scale=k,h=h[j],assignment_sd=V[j,j]**.5)
    for i,kind in enumerate(['isotropic','velocity','paired']):
        if i<2:
            d=y[:,i]
            x=A[:,i]
            v=E[:,i]
            l=first[:,i]
            counts=f['data'][:,i,:3]
            info=dict(mean_count=counts[:,0].mean(),sd_count=counts[:,0].std(ddof=1),
                      expected=counts[:,2].mean(),common=counts[:,1].sum()/counts[:,0].sum(),
                      variance=f['latent'][i],assignment_sd=null_sd,ratio_sd=x.std(ddof=1)/null_sd)
        else:
            d=y[:,1]-y[:,0]
            x=A[:,1]-A[:,0]
            v=E[:,1]-E[:,0]
            l=first[:,1]-first[:,0]
            info={}
        prediction=float(i!=0)
        r=v@h
        se=x.std(ddof=1)/np.sqrt(n)
        ref_se=r.std(ddof=1)/np.sqrt(REFERENCE)
        # Monte Carlo uncertainty of both components, conditional on the estimated projection.
        error=np.hypot(se,ref_se)
        t=(x.mean()-prediction)/error
        key=dict(sample=tag,model=kind)
        yield 'amplitude',dict(**key,**info,draws=n,prediction=prediction,measured=x.mean(),
                       sd=x.std(ddof=1),mc_se=se,window_se=ref_se,se=error,t=t,
                       p=2.*student.sf(abs(t),n-1),median=np.median(x),
                       lo=np.quantile(x,.025),hi=np.quantile(x,.975))
        for j,name in enumerate(SCALES[1:]):
            values=d[:,j]
            err=values.std(ddof=1)/np.sqrt(n)
            target=v[:,j].mean()
            window_se=v[:,j].std(ddof=1)/np.sqrt(REFERENCE)
            yield 'angles',dict(**key,scale=name,linear=l[:,j].mean(),prediction=target,
                          window_se=window_se,measured=values.mean(),se=err,
                          t=(values.mean()-target)/np.hypot(err,window_se))
    for k,u in enumerate(f['data']):
        yield 'pairs',dict(sample=tag,trial=k,isotropic=A[k,0],velocity=A[k,1],
                      change=A[k,1]-A[k,0],n0=int(u[0,0]),n1=int(u[1,0]),shared=int(u[0,1]),
                      **{q+str(j):u[j,i+3] for i,q in enumerate(SCALES[1:]) for j in [0,1]})


def main():
    out={}
    for tag in MODELS:
        for key,row in analyze(tag,read(tag)):
            out.setdefault(key,[]).append(row)
    for key,rows in out.items():
        t=pd.DataFrame(rows)
        if key=='amplitude':
            t['holm']=holm(t.p.values)
            print(t[['sample','model','prediction','measured','sd','se','t','p','holm','ratio_sd']]
                  .round(6).to_string(index=False))
        t.to_csv(OUT/f'slab_{key}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

