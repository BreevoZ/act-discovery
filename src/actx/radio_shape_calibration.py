"""Z66b. Exact sign-orbit calibration and deliberately violated sky models."""
import numpy as np
from scipy.stats import rankdata
from . import radio_shape as r

z=r.z
FAMILY=165
SIZE=2**14
REPS=512
MODELS=['independent','lognormal','shared15','shared40']


def residual(m,x):
    y=x[:,1:]-x[:,:1]
    return y-m[:,None]*(y.sum(axis=0)/m.sum())


def errors(up,down,n):
    """For each realization flag any false contrast and any false trough."""
    i,j=np.triu_indices(n,1)
    up=np.atleast_2d(up)
    down=np.atleast_2d(down)
    rise=np.zeros((len(up),n),bool)
    fall=np.zeros_like(rise)
    for k in range(1,n-1):
        rise[:,k]=up[:,i==k].any(axis=1)
        fall[:,k]=down[:,j==k].any(axis=1)
    return np.stack([up.any(axis=1)|down.any(axis=1),
             up.any(axis=1)&down.any(axis=1),(rise&fall).any(axis=1)],axis=1)


def orbit(m,x):
    """All assignments on the 15 most populated cells after full-sample centering."""
    M=15
    w=np.argsort(-m,kind='stable')[:M]
    a=residual(m,x)[w]
    patterns=np.vstack(list(z.subsets(M,1<<M,0)))
    draws=2.*patterns-1.
    v=draws@np.column_stack([np.zeros(M),a])
    i,j=np.triu_indices(x.shape[1],1)
    t=v[:,j]-v[:,i]
    rank=.025*len(draws)/FAMILY
    up=rankdata(-t,axis=0,method='max')<=rank
    down=rankdata(t,axis=0,method='max')<=rank
    for o in [0,len(t)//3,-1,int(np.argmax(abs(t[:,0]))),int(np.argmax(up.any(axis=1)))]:
        xx=np.column_stack([np.zeros(M),a])*draws[o,:,None]
        avg,tie=z.means(m[w],xx,1<<M,0)
        _,_,low,high,_=z.limits(avg,tie,[.05/FAMILY])
        np.testing.assert_equal(low[0]>0.,up[o])
        np.testing.assert_equal(high[0]<0.,down[o])
    result=errors(up,down,x.shape[1])
    if result[:,0].mean()>.05/3.:
        raise ArithmeticError('exact family bound')
    return result


def synthetic(n,parent,metric,model,rng):
    size=(n,metric.shape[0])
    g=rng.normal(size=size)
    if model=='lognormal':
        # Mean zero, variance one, highly skewed independent innovations.
        g=(np.exp(g-.5)-1.)/np.sqrt(np.e-1.)
    elif model in ['shared15','shared40']:
        rho=float(model[6:])/100.
        h=rng.normal(size=(1+max(parent),metric.shape[0]))
        g=np.sqrt(rho)*h[parent]+np.sqrt(1.-rho)*g
    elif model!='independent':
        raise ValueError('noise')
    return np.column_stack([np.zeros(n),g@metric.T])


def trial(x,rng,size=SIZE,family=FAMILY):
    """Zero is excluded when sufficiently few subset sums cross it."""
    i,j=np.triu_indices(x.shape[1],1)
    flip=rng.integers(0,2,size=(size-1,len(x)),dtype=np.uint8)
    m=flip.astype(float)@x
    t=m[:,j]-m[:,i]
    lim=size*.025/family
    up=(1.+(t<=0.).sum(axis=0))<=lim
    down=(1.+(t>=0.).sum(axis=0))<=lim
    return errors(up,down,x.shape[1])[0]


def record(tag,model,n,scale,size,out):
    row=dict(sample=tag,model=model,blocks=n,parent=scale,size=size,reps=len(out),
             budget=.05/3.)
    for k,v in zip(['any','nonmonotone','trough'],out.T,strict=True):
        lo,hi=wilson(len(v),v.sum())
        row.update({k:int(v.sum()),k+'_rate':v.mean(),k+'_lo':lo,k+'_hi':hi})
        if model=='orbit':
            row[k+'_lo']=row[k+'_hi']=v.mean()
    print(tag,model,row['any'],row['nonmonotone'],row['trough'],flush=True)
    return row


def wilson(n,k):
    z=1.96
    p=k/n
    c=(p+.5*z*z/n)/(1.+z*z/n)
    w=z*np.sqrt(p*(1.-p)/n+.25*z*z/n**2)/(1.+z*z/n)
    return max(0.,c-w),min(1.,c+w)


def run():
    rows=[]
    for tag,case,scale,seed,(k,m,x) in r.samples():
        if case!='paired' or scale!=(6,0):
            continue
        rows.append(record(tag,'orbit',15,0,2**15,orbit(m,x)))
        v=residual(m,x)/np.sqrt(m[:,None])
        metric=np.linalg.cholesky(v.T@v/len(k))
        parent=np.unique(r.h.a.c.g.r.region(k,18,0),return_inverse=True)[1]
        base=118110+1000*len(k)
        for j,model in enumerate(MODELS):
            rng=np.random.default_rng(base+j)
            out=[]
            for u in range(REPS):
                sky=synthetic(len(k),parent,metric,model,rng)*np.sqrt(m[:,None])
                out.append(trial(sky,rng))
            rows.append(record(tag,model,len(k),18 if model.startswith('shared') else 0,SIZE,np.array(out)))
    r.write('calibration',rows)


if __name__=='__main__':
    run()
