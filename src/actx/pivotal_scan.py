"""S1. Localize the jump with finer radial bins and spatially resampled scans."""
from time import monotonic
import numpy as np
import pandas as pd
from .pivotal_pairs import inputs,atomic,DERIVED
from .pivotal_analysis import selections,OUT
from .pivotal import kernel,weights,masks,analyze,contrast,intercepts
from .measure import sky_blocks
from .exclusion import arcmin_mpc
from .inference import holm

EDGES=np.round(np.arange(.6,1.401,.01),5)
HIST=np.round(np.arange(.4,1.601,.01),5)


class Aggregator:
    """Counts and intercepts accumulated directly by cell."""
    def __init__(self,a,p,valid,objects,variant='data',limit=1.72):
        use=valid&(p['x']<=limit)&objects[p['i']]
        w=weights(p,variant)
        use&=w!=0.
        cells,h=np.unique(sky_blocks(a.ra.values,a.dec.values),return_inverse=True)
        self.total=np.bincount(h.ravel()[objects],minlength=len(cells))
        self.g=np.flatnonzero(self.total>0)
        self.labels=h.ravel()[p['i'][use]]
        self.x=p['x'][use]
        self.w=w[use]
        self.n=objects.sum()
        self.cells=cells[self.g]
        self.total=self.total[self.g]
        self.tag=np.searchsorted(self.g,self.labels)
        np.testing.assert_equal(self.g[self.tag],self.labels)

    def stats(self,frames):
        mu=frames.sum(axis=0)/self.n
        y=(frames-self.total[:,None]*mu[None,:])/self.n
        n=len(self.g)
        err=(n/(n-1)*(y*y).sum(axis=0))**.5
        return mu,err

    def histogram(self,edges):
        m=len(edges)-1
        ix=np.searchsorted(edges,self.x,side='right')-1
        use=(ix>=0)&(ix<m)
        k=self.tag[use]*m+ix[use]
        return np.bincount(k,weights=self.w[use],minlength=len(self.g)*m).reshape(-1,m)/np.diff(edges)

    def scan(self,h):
        out=[]
        for e in EDGES:
            hit=abs(self.x-e)<h
            x=self.x[hit]-e
            y=kernel(abs(x),h)*self.w[hit]*np.where(x>0.,-1.,1.)
            out.append(np.bincount(self.tag[hit],weights=y,minlength=len(self.g)))
        return np.array(out).T


def scan_summary(group,h,field,draws=3999):
    r=group.scan(h)
    mu,se=group.stats(r)
    j=np.flatnonzero(EDGES==1.).item()
    # Gaussian multiplier perturbations of geographic influence vectors.
    influence=(r-group.total[:,None]*mu[None,:])/group.n
    n=len(influence)
    rng=np.random.default_rng(247071)
    z=rng.normal(size=(draws,n))@influence*np.sqrt(n/(n-1))
    maxq=np.quantile((abs(z)/se[None,:]).max(axis=1),.95)
    best=EDGES[np.argmax(mu+z,axis=1)]
    peaks=np.quantile(best,[.025,.5,.975])
    data=pd.DataFrame(dict(field=field,h=h,x=EDGES,estimate=mu,se=se,t=mu/se,
                           simultaneous_lo=mu-se*maxq,simultaneous_hi=mu+se*maxq))
    diagnostics=dict(field=field,n=group.n,h=h,blocks=n,peak=EDGES[np.argmax(mu)],peak_height=mu.max(),
                     peak_t=np.max(mu/se),at_one=mu[j],se=se[j],simul95=maxq,simul_lo=mu[j]-se[j]*maxq,
                     peak_lo=peaks[0],peak_mid=peaks[1],peak_hi=peaks[2])
    return data,diagnostics


def radial(a,p,b):
    profiles=[]
    scans=[]
    peaks=[]
    for key,name in [('primary','data'),('primary','random'),('separated','data'),('separated','random'),
                     ('precise','data'),('tight','data'),('remote','data'),('negative','data')]:
        use=selections(a,key,6)
        f=Aggregator(a,p,b[key],use,name)
        h=f.histogram(HIST)
        d,s=f.stats(h)
        profile=pd.DataFrame(dict(window=key,survey=name,x=.5*(HIST[1:]+HIST[:-1]),n=f.n,rate=d,se=s))
        profiles.append(profile)
        for width in [.1,.2]:
            y,q=scan_summary(f,width,key+'_'+name)
            if width==.2:
                check=contrast(a,intercepts(len(a),p['i'][b[key]],p['x'][b[key]],weights(p,name)[b[key]]),use)
                np.testing.assert_allclose([q['at_one'],q['se']],[check['estimate'],check['se']],atol=1.e-12)
            peaks.append(q)
            scans.append(y)
    return [pd.concat(v,ignore_index=True) for v in [profiles,scans]]+[pd.DataFrame(peaks)]


def alternates(a,p,b):
    # Check fixed and randomized boundaries without extrapolating the compact pair lists.
    theta=a.r500.values*arcmin_mpc(a.z.values)
    rad=a.r500.values
    g=1000*a.spec.values+100*a.source.values+np.floor(a.z.values/.05+1.e-9).astype(int)
    rng=np.random.default_rng(1915)
    out=[]
    for key in ['primary','separated']:
        mask=selections(a,key,6)
        use=b[key]&(p['g']==0)&mask[p['i']]
        x=p['x'][use]
        i=p['i'][use]
        w=p['w'][use]
        tag=g.copy()
        levels=[np.flatnonzero(mask&(tag==q)) for q in np.unique(g[mask])]
        trials=[('recorded',np.ones(len(a))),('angle',theta/1.2),('proper',rad/.5)]
        for _ in range(64):
            v=rad.copy()
            for ix in levels:
                v[ix]=rng.permutation(rad[ix])
            trials.append(('permuted',rad/v))
        for num,(label,factor) in enumerate(trials):
            ok=mask&(3.*factor>=1.2)
            val=intercepts(len(a),i,x*factor[i],w)
            out.append(dict(test=label,index=num,window=key,**contrast(a,val,ok)))
        val=intercepts(len(a),i,x,w)
        for lo,hi in [(0.,.95),(.95,1.15),(1.15,1.4),(1.4,5.)]:
            apply=mask&(theta>=lo)&(theta<hi)
            out.append(dict(test='bin',index=lo,window=key,**contrast(a,val,apply)))
    return pd.DataFrame(out)


def main():
    start=monotonic()
    a,p=inputs()
    b=masks(a,p)
    prof,scan,peak=radial(a,p,b)
    for name,df in [('radial',prof),('scan',scan),('peak',peak)]:
        df.to_csv(OUT/('pivotal_'+name+'.csv'),index=False,float_format='%.12g')
    print(peak[['field','h','peak','peak_t','at_one','simul_lo','peak_lo','peak_hi']].round(4).to_string(index=False),flush=True)
    mod=alternates(a,p,b)
    mod.to_csv(OUT/'pivotal_placebo.csv',index=False,float_format='%.12g')
    print(mod.groupby(['test','window']).estimate.agg(['mean','min','max']).round(4))
    print('seconds',round(monotonic()-start,1))


if __name__=='__main__':
    main()
