"""P. Test a common optical direction for the two fitted mean signals."""
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import chi2,t
from .mark_stats import sums
from .member_local import locality,direct


def orthogonal(phi):
    return np.stack([-np.sin(phi),np.cos(phi)],axis=-1)


def split(channels,uncertainty,phi):
    v=orthogonal(np.asarray(phi))
    vals=v@channels.T
    C=uncertainty.reshape(2,2,2,2)
    V=np.einsum('...a,iajb,...b->...ij',v,C,v)
    return vals,V


def distance(channels,uncertainty,phi):
    u,V=split(channels,uncertainty,phi)
    return (u*np.linalg.solve(V,u[...,None])[...,0]).sum(axis=-1)


def minimum(channels,uncertainty,n=2048):
    # Period pi. Refine each local minimum. At the joint null there may be
    # several nearly identical best directions and no identifiable index.
    if np.min(np.linalg.eigvalsh(uncertainty))<=0:
        raise ValueError('Degenerate coefficient uncertainty')
    grid=np.arange(n)*np.pi/n
    d=distance(channels,uncertainty,grid)
    if np.ptp(d)<=np.finfo(float).eps*16*max(1.,np.max(d)):
        best=0.
    else:
        where=np.flatnonzero((d<=np.roll(d,1))&(d<=np.roll(d,-1)))
        minima=[]
        for j in where:
            p=grid[j]
            r=np.pi/n
            opt=minimize_scalar(lambda x:distance(channels,uncertainty,x),
                                bounds=(p-r,p+r),method='bounded',options={'xatol':1.e-13})
            if not opt.success:
                raise RuntimeError(opt.message)
            minima.append((opt.fun,opt.x))
        best=min(minima)[1]
    best=(best+np.pi/2)%np.pi-np.pi/2
    v=distance(channels,uncertainty,best)
    return dict(angle=np.rad2deg(best),q=v,p=chi2.sf(v,2),p1=chi2.sf(v,1))


def estimate(a,x,y,parts=3,width=6.,offset=0.,extra=(),local=True):
    area,parent=locality(a.ra.values,a.dec.values,parts,width,offset)
    flag=2*(a.source.values-1)+(a.z.values>.9).astype(int)
    if local:
        area=np.unique(area*4+flag,return_inverse=True)[1].ravel()
    else:
        area=np.zeros(len(a),int)
    u=(a.z.values-.15)/.05
    j=np.floor(u+1.e-10).astype(int)
    g=np.unique(2*j+a.source.values,return_inverse=True)[1].ravel()
    controls=[np.ones(len(a)),u-j-.5]
    for key in extra:
        z=a[key].values
        controls.append((z-z.mean())/z.std())
    X=np.column_stack(controls)
    R=direct(g,X,area,np.column_stack([x,y]))
    p=x.shape[1]
    U,V=R[:,:p],R[:,p:]
    if np.linalg.cond(U)>1.e5:
        raise ValueError('Insufficient independent optical variation')
    h=U@np.linalg.inv(U.T@U)
    B=h.T@V
    np.testing.assert_allclose(B,h.T@y,atol=1.e-8)
    np.testing.assert_allclose(h.T@x,np.eye(p),atol=1.e-8)
    E=V-U@B
    b,z=np.unique(parent,return_inverse=True)
    n=len(b)
    score=sums(z.ravel(),(E[:,:,None]*h[:,None,:]).reshape(len(E),-1))
    cov=(score.T@score)*n/(n-1)
    return dict(B=B.T,cov=cov,w=h,info=U.T@U,score=score,n=len(a),blocks=n,area=area,g=g,
                used=(np.bincount(area)[area]>1).sum(),neff=1./np.sum(h*h,axis=0))


def conjunction(est,se,dof):
    pv=t.sf(est/se,dof)
    pn=t.cdf(est/se,dof)
    return min(1.,2*min(max(pv[0],pn[1]),max(pn[0],pv[1])))
