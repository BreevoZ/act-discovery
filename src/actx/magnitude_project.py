"""Partial slopes on signed half-differences with exact stratum intercepts."""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import csr_matrix
from . import magnitude as m


@dataclass
class Contrast:
    D:csr_matrix
    index:np.ndarray
    root:np.ndarray
    norm:np.ndarray

    def remove(self,x):
        """Subtract fitted intercepts in coordinates weighted by sqrt(H)."""
        total=np.zeros((len(self.norm),x.shape[1]))
        np.add.at(total,self.index,self.root[:,None]*x)
        return x-self.root[:,None]*(total/self.norm[:,None])[self.index]

    def forward(self,x):
        if x.ndim!=2 or x.shape[0]!=self.D.shape[1] or not np.isfinite(x).all():
            raise ValueError('invalid feature')
        return self.remove(self.D@x)

    def separate(self,x):
        n,p=len(x),x.shape[1]
        y=np.zeros((n,len(self.norm),p))
        y[np.arange(n),self.index]=x
        return y.reshape(n,len(self.norm)*p)

    def back(self,w):
        return self.D.T@self.remove(w)


def design(q,h,width=.2):
    """Rows of D are orthogonal unit vectors on the participating bins."""
    if (not len(q) or q.ndim!=1 or q.shape!=h.shape or not width>0. or
        (q==0.).any() or not np.isfinite(q).all() or not np.isfinite(h).all()):
        raise ValueError('unsupported proxy')
    ix=m.bins(h)
    p=(q>0.).astype(int)
    u=np.floor(abs(q)/width).astype(int)
    step=int(u.max())+1
    keys,k=np.unique(ix*step+u,return_inverse=True)
    k=k.ravel()
    n=np.bincount(2*k+p,minlength=2*len(keys)).reshape(-1,2)
    take=n.min(axis=1)>0
    active=take[k]
    n1=n[take]
    root=2./np.sqrt(1./n1[:,0]+1./n1[:,1])
    i=np.cumsum(take)[k[active]]-1
    w=(2*p[active]-1)*root[i]/(2.*n[k[active],p[active]])
    D=csr_matrix((w,(i,np.flatnonzero(active))),shape=(len(root),len(q)))
    index=m.bins(keys[take]//step)
    return Contrast(D,index,root,np.bincount(index,weights=root**2))


def residual(y,X):
    """Regress out column space. Normalize non-negligible columns before SVD."""
    if X.ndim!=2 or y.ndim!=1 or len(X)!=len(y) or not np.isfinite(X).all():
        raise ValueError('features')
    norm=np.linalg.norm(X,axis=0)
    use=norm>1.e-11
    if not use.any():
        return y.copy(),0
    A=X[:,use]/norm[use]
    U,s,_=np.linalg.svd(A,full_matrices=False)
    rank=(s>s[0]*1.e-9).sum()
    b=U[:,:rank]
    fit=y-b@(b.T@y)
    if np.max(abs(A.T@fit))>1.e-7*max(1.,np.linalg.norm(y)):
        raise ArithmeticError('design imbalance')
    if np.linalg.norm(fit)<1.e-10*max(1.,np.linalg.norm(y)):
        fit[:]=0.
    return fit,int(rank)


def signed(q,x):
    return np.column_stack([x,x*np.sign(q)[:,None]])


def project(q,h,z,survey,environment,width=.2):
    c=design(q,h,width)
    qbar=c.forward(q[:,None])[:,0]
    dz=z-z.mean()
    basic=c.forward(np.column_stack([abs(q),dz,dz*np.sign(q)]))
    cols={'trend':c.separate(basic),'redshift':c.separate(basic[:,1:]),
          'survey':c.forward(signed(q,survey)),'environment':c.forward(signed(q,environment))}
    rank=[]
    fit=[]
    for name,sets in MODELS.items():
        if not sets:
            y,r=qbar,0
        else:
            y,r=residual(qbar,np.column_stack([cols[t] for t in sets]))
        fit.append(y)
        rank.append(r)
    fit=np.column_stack(fit)
    weights=c.back(fit)
    exposure=(weights**2).sum(axis=0)
    np.testing.assert_allclose(weights.T@q,exposure,atol=1.e-8,rtol=2.e-8)
    np.testing.assert_allclose(exposure,(fit**2).sum(axis=0),atol=1.e-8,rtol=2.e-8)
    np.testing.assert_allclose(weights[:,0],m.match(q,h,width).matched,atol=2.e-11)
    if np.any(exposure[-1]>exposure+1.e-8*max(1.,exposure[0])):
        raise ArithmeticError('unnested information')
    return weights,np.array(rank),len(c.root)-len(c.norm)


MODELS={'matched':(), 'redshift':('redshift',), 'trend':('trend',),
        'survey':('survey',), 'environment':('environment',),
        'combined':('trend','survey'), 'all':('trend','survey','environment')}
