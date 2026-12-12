"""W3f. Monte Carlo conditional variance and local response to excess close-redshift pairs."""
from time import monotonic
import numpy as np
import pandas as pd
from .dual_radial import NEAR,REMOTE,TARGET,DISTANT,Radial,KEYS
from .edge_project import Projection,incidence
from .tracer_pair import OUT

DRAWS=32768


def sample(rng,n):
    t=rng.uniform(0.,160.,size=(n,2))
    z=rng.uniform(.59,.74,n)
    weight=rng.uniform(.45,1.6,n)
    return t,z,weight


def design(rng,cross):
    X,x,u=sample(rng,80)
    Y,y,v=sample(rng,90) if cross else (X,x,u)
    n,m=len(x),len(y)
    i,j=np.indices((n,m)).reshape(2,-1) if cross else np.triu_indices(n,1)
    theta=np.linalg.norm(X[i]-Y[j],axis=1)
    k=theta>=3.
    edges=incidence(i,j+n if cross else j,n+m if cross else n)
    bad=incidence(i[~k],j[~k]+n if cross else j[~k],edges.shape[1])
    Z=np.eye(4)[np.searchsorted([30.,60.,120.],theta)]
    Z[~k]=0.
    proj=Projection(edges.T@Z,bad,n if cross else None)
    c,a=proj.weights(np.array([1.,0.,-1.,0.]))
    h=(Z@c-edges@a)*k
    weights=[]
    for bins,target in [(NEAR,TARGET),(REMOTE,DISTANT)]:
        q=Radial(x,y if cross else None,u,v if cross else None,bins,target)
        weights.append(q.weights(i,j))
    W=np.column_stack(weights)
    matrix=np.zeros((n,m,len(KEYS)))
    matrix[i,j]=q.dim*W
    if not cross:
        matrix[j,i]=q.dim*W
    var=q.dim*(h@h)*(W.T@W)
    close=(abs(x[:,None]-y[None,:])<.01).astype(float)
    return h,Z[:,0],matrix,var,close,i,j


def simulate(cross,draws=DRAWS):
    rng=np.random.default_rng(17269+cross)
    h,A,Q,V,F,i,j=design(rng,cross)
    n,m=Q.shape[:2]
    values=[]
    for k in range(0,draws,128):
        count=min(128,draws-k)
        p=rng.random((count,n)).argsort(axis=1)
        r=rng.random((count,m)).argsort(axis=1) if cross else p
        idx=p[:,i]*m+r[:,j]
        phi=F.ravel()[idx]@A
        y=np.stack([v.ravel()[idx]@h for v in np.moveaxis(Q,-1,0)],axis=1)
        values.append(np.column_stack((y,phi)))
    sim=np.vstack(values)
    T=sim[:,:3]
    phi=sim[:,3]-sim[:,3].mean()
    out=[]
    sig=phi.std(ddof=1)
    for j,label in enumerate(KEYS):
        x=T[:,j]
        target=float(label!='distant')
        z=(x-x.mean())*phi
        out.append(dict(cross=cross,kernel=label,draws=len(phi),mean=x.mean(),se=x.std(ddof=1)/len(x)**.5,
                        predicted=V[j,j]**.5,measured=x.std(ddof=1),local=target,
                        derivative=z.sum()/(len(x)-1),mc_se=z.std(ddof=1)/len(x)**.5))
    tilts=[]
    for s in [0.,.25,.5,1.,1.5,2.]:
        eps=s/sig
        weight=np.exp(eps*phi)
        weight/=weight.sum()
        m=weight@T
        err=np.sqrt((weight**2)@(T-m)**2)
        for j,label in enumerate(KEYS):
            tilts.append(dict(cross=cross,kernel=label,scale=s,epsilon=eps,ess=1./(weight@weight),
                              observed=m[j],mc_se=err[j],linearized=eps*float(label!='distant')))
    return out,tilts


if __name__=='__main__':
    start=monotonic()
    samples=[simulate(k) for k in (False,True)]
    for i,name in enumerate(['simulation','tilts']):
        f=pd.DataFrame(x for t in samples for x in t[i])
        f.to_csv(OUT/f'dualgraph_{name}.csv',index=False,float_format='%.12g')
        if i==0:
            print(f.round(5).to_string(index=False))
    print(round(monotonic()-start,1),flush=True)
