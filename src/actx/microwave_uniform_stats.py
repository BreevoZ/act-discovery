"""Z52. Geographic inference on signed microwave profiles."""
import numpy as np
from . import microwave_uniform as u,microwave_shift_stats as st

a,m=u.a,u.m
MODES=dict(main=[1.,-.8,-.8],plain=[1.,0.,0.],center=[1.,0.,-4.],sides=[1.,-1.,0.])
LABELS=['both','west','north','cross','level']
IND=np.array([12,15])
REF=15


def group(n,f,status):
    idx=dict(miss=[0],hit=[1],all=[0,1])[status]
    count=n[:,:,idx].sum(axis=2)
    z=f[:,:,idx].sum(axis=2)
    level,x,y,cross=np.moveaxis(z,-1,0)
    z=np.stack([.5*(x+y),x,y,cross,level],axis=-1)
    use=count.sum(axis=1)>0
    return use,count[use],z[use]


def combine(values,coef):
    return np.einsum('ik...,k->i...',values,np.asarray(coef,float))


def contrast(count,f,coef):
    weight=combine(count,coef)
    total=combine(f,coef)
    d=weight.sum()
    key=dict(net=d,B=count[:,0].sum(),side=count[:,1].sum(),center=count[:,2].sum(),
             blocks=len(weight),negative=(weight<0.).sum(),min_den=(d-weight).min(),
             effective=d**2/max(weight@weight,1.),valid=int(d>1.e-9 and (d-weight>1.e-9).all()))
    return key,weight,total


def summary(n,w):
    den=np.r_[n.sum(),n.sum()-n]
    if (den<=0.).any():
        raise ArithmeticError('weak denominator')
    vals=np.concatenate([w.sum(axis=0,keepdims=True),w.sum(axis=0)-w],axis=0)
    v=vals/den.reshape((-1,)+(1,)*(w.ndim-1))
    se=v[1:].std(axis=0)*np.sqrt(len(n)-1.)
    return v[0],se,v[1:]


def resample(n,v,draws=st.NBOOT,seed=519895):
    count=len(n)
    rng=np.random.default_rng(seed)
    result=[]
    for j in range(0,draws,500):
        k=rng.multinomial(count,np.full(count,1./count),min(500,draws-j))
        den=k@n
        keep=den>0.
        num=k[keep]@v.reshape(count,-1)
        result.append((num/den[keep,None]).reshape((-1,)+v.shape[1:]))
    return np.concatenate(result)


def base_terms(n,z):
    """At d=+7.5, R=2, scale sums by N_B for inference on the removal factor."""
    return n[:,0],np.stack([z[:,0,1,REF,:,0],z[:,1:,1,REF,:,0].sum(axis=1)],axis=-1)


def requirement(n,z):
    w,f=base_terms(n,z)
    point,se,loo=summary(w,f)
    a,b=point.T
    den=loo[:,:,1]
    valid=(np.sign(den)==np.sign(b)).all(axis=0)&(abs(b)>2.*se[:,1])
    output=[]
    for j in range(len(a)):
        row=dict(unadjusted=a[j],reference=b[j],reference_se=se[j,1],stable=int(valid[j]))
        if valid[j]:
            ratio=loo[:,j,0]/den[:,j]
            row.update(required=a[j]/b[j],se=ratio.std()*np.sqrt(len(w)-1.))
        output.append(row)
    return output


def scan(n,z):
    w,f=base_terms(n,z)
    mean,se,loo=summary(w,f)
    for factor in np.arange(0,33)*.05:
        v=mean[:,0]-factor*mean[:,1]
        err=(loo[:,:,0]-factor*loo[:,:,1]).std(axis=0)*np.sqrt(len(w)-1.)
        yield factor,v,err


def max_test(z,draws=19999,seed=4967218):
    """Geographic sign symmetry test of the joint zero by the strongest standardized sum."""
    x=z/np.linalg.norm(z,axis=0)
    score=abs(x.sum(axis=0)).max()
    rng=np.random.default_rng(seed)
    count=0
    for k in range(0,draws,1000):
        b=rng.integers(0,2,size=(min(1000,draws-k),len(z)),dtype=np.int8)
        count+=(abs((2.*b-1.)@x).max(axis=1)>=score-1.e-10).sum()
    return score,(1.+count)/(1.+draws)
