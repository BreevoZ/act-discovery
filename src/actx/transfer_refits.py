"""Y2b. Refit the angular forecast on leaving sky zones out and compare attenuation diagnostics."""
from dataclasses import dataclass
from time import monotonic
import numpy as np
import pandas as pd
from .transfer_sky import load,training,OUT
from .transfer_grid import read_grid,tracers
from .transfer_area import transform,risk
from .tomo_fit import equations,fit_normal,add,SECTORS,folds
from .conditional_checks import merge_blocks

DRAWS=128
SEED=3527812
METRICS=['gain','slope','correlation','rms_pred','rms_actual','noise_fraction','slope_trace',
         'slope_split','split_fraction','gain_trace','gain_split']
REGIONS=[(6.,0.),(12.,0.),(12.,6.),(18.,0.),(24.,0.),(24.,12.),(36.,0.)]


def split_beta(cal,train,splits):
    """A set of complementary region-split fits on identical sector exclusions."""
    m=splits*train[None,:,:]
    w=m.reshape(-1,m.shape[-1])
    r=cal.b.shape[1]
    A=(w@cal.A.reshape(len(cal.blocks),-1)).reshape(-1,r,r)
    b=w@cal.b
    Af=np.einsum('fg,gij->fij',train,cal.A)
    bf=train@cal.b
    A=A.reshape(len(splits),len(train),r,r)
    b=b.reshape(len(splits),len(train),r,1)
    x=np.linalg.solve(A,b)[...,0]
    y=np.linalg.solve(Af[None]-A,bf[None,:,:,None]-b)[...,0]
    return x,y


def estimates(A,b,c,n,beta,noise,x,y):
    xx=np.einsum('fi,fij,fj->',beta,A,beta)
    xy=(beta*b).sum()
    penalty=np.einsum('fij,fij->',noise,A)
    basic=transform(np.array([xy,xx,c])/n)
    # Use means of products, not a mean of ratios.
    split_xx=np.einsum('rfi,fij,rfj->',x,A,y)/len(x)
    split_xy=((.5*(x+y)).mean(axis=0)*b).sum()
    return np.r_[basic,penalty/xx,xy/(xx-penalty),split_xy/split_xx,
                 1.-split_xx/xx,(2.*xy-xx+penalty)/c,(2.*split_xy-split_xx)/c]


@dataclass
class Target:
    tag: str
    blocks: np.ndarray
    n: np.ndarray
    A: np.ndarray
    b: np.ndarray
    c: np.ndarray

    @classmethod
    def build(cls,name,blocks,x,y):
        h,g,n=np.unique(blocks,return_inverse=True,return_counts=True)
        return cls(name,h,n,*equations(x,y,g,n))

    def evaluate(self,omit,beta,V,x,y):
        k=folds(self.blocks)
        use=~np.isin(self.blocks,omit)
        A=add(k[use],self.A[use],SECTORS)
        b=add(k[use],self.b[use],SECTORS)
        return estimates(A,b,self.c[use].sum(),self.n[use].sum(),beta,V,x,y)


def training_uncertainty(delta,train,region):
    """Approximate covariance of fitted coefficients from uncentered geographic derivatives."""
    b,g=np.unique(region,return_inverse=True)
    z=add(g,delta.transpose(1,0,2),len(b)).transpose(1,0,2)
    count=(add(g,train.T,len(b))>0.).sum(axis=0)
    return (z.transpose(0,2,1)@z)*(count/(count-1.))[:,None,None]


def joint(cal,targets):
    rng=np.random.default_rng(SEED)
    blocks=np.unique(np.concatenate([cal.blocks]+[u.blocks for u in targets]))
    splits=rng.integers(0,2,size=(DRAWS,1,len(cal.blocks))).astype(float)
    results=[]
    labels=['distant','joint','distant_minus_joint']
    for width,offset in REGIONS:
        cells=merge_blocks(blocks,width,offset)
        traincells=merge_blocks(cal.blocks,width,offset)
        samples=[]
        for region in [None]+list(np.unique(cells)):
            omit=blocks[cells==region] if region is not None else []
            train=(cal.train&~np.isin(cal.blocks,omit)).astype(float)
            beta,delta,_,_=fit_normal(cal.A,cal.b,train)
            V=training_uncertainty(delta,train,traincells)
            # Keep the random split of original cells fixed across all delete-group refits.
            x,y=split_beta(cal,train,splits)
            d,h=(u.evaluate(omit,beta,V,x,y) for u in targets)
            samples.append([d,h,d-h])
        q=np.array(samples)
        m=q[1:]
        n=len(m)
        j=np.linalg.norm(m-m.mean(axis=0),axis=0)*np.sqrt((n-1.)/n)
        for a,label in enumerate(labels):
            for i,key in enumerate(METRICS):
                z=m[:,a,i]
                val=q[0,a,i]
                null=1. if label!='distant_minus_joint' and key.startswith('slope') else 0.
                results.append(dict(region=label,width=width,offset=offset,groups=n,quantity=key,value=val,
                            jackknife=j[a,i],t=(val-null)/j[a,i],minimum=z.min(),maximum=z.max(),
                            seed=SEED,splits=DRAWS))
        print(width,offset,'complete',flush=True)
    return pd.DataFrame(results)


def run():
    now=monotonic()
    a,b,u,r=load()
    X,y,fit,diff,cal=training(a,u)
    q=read_grid()
    k=q.res==256
    t=tracers(q)
    z=fit&r.valid.values
    targets=[Target.build('distant',q.block.values[k],t[k],q.MV_long.values[k]),
             Target.build('joint',u.block.values[z],X[z],r.MV_long.values[z])]
    df=joint(cal,targets)
    h=df[df.width==6.]
    for label,x,v,m in [('distant',t[k],q.MV_long.values[k],q.block.values[k]),
                         ('joint',X[z],r.MV_long.values[z],u.block.values[z])]:
        ref=risk(cal,m,x,v)
        np.testing.assert_allclose(ref.values,h[h.region==label].iloc[:5].value.values,atol=1.e-11)
    print(h[['region','quantity','value','jackknife','t','minimum','maximum']].round(6).to_string(index=False))
    print('elapsed',round(monotonic()-now,1))
    df.to_csv(OUT/'transfer_area_refits.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
