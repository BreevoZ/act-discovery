"""V5. Held-out angular-map regression with analytic, shared training and test derivatives."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from .measure import sky_blocks
from .matched_rank import add

SECTORS=12


def longitude(blocks):
    mid=(blocks//1000+.5)*6.-90.
    cols=np.maximum(1,np.rint(60*np.cos(np.deg2rad(mid))))
    return 360.*((blocks%1000)+.5)/cols


def folds(blocks):
    return np.floor(longitude(blocks)/30.).astype(int)%SECTORS


def training(blocks,buffer=12.,in_sample=False):
    center=15.+30.*np.arange(SECTORS)
    distance=np.abs((longitude(blocks)[None,:]-center[:,None]+180.)%360.-180.)
    if in_sample:
        return np.ones_like(distance,dtype=bool)
    retain=distance>=15.+buffer-1.e-10
    retain[folds(blocks),np.arange(len(blocks))]=False
    return retain


def demean(matrix,groups,n):
    return matrix-(add(groups,matrix,len(n))/n[:,None])[groups]


def equations(X,y,g,n):
    h=demean(X,g,n)
    v=demean(y[:,None],g,n)[:,0]
    A=add(g,h[:,:,None]*h[:,None,:],len(n))
    b=add(g,h*v[:,None],len(n))
    c=np.bincount(g,v*v,minlength=len(n))
    return A,b,c


def fit_normal(A,b,train):
    """One coefficient column per held-out sector plus the calibration-cell influence."""
    gram=np.einsum('fg,gij->fij',train,A)
    cross=np.einsum('fg,gj->fj',train,b)
    scale=np.sqrt(gram.diagonal(axis1=1,axis2=2))
    if not np.isfinite(scale).all() or (scale<=0.).any():
        raise ValueError('Nonpositive variance')
    eig=np.linalg.eigvalsh(gram/scale[:,None,:]/scale[:,:,None])
    if eig.min()<1.e-7:
        raise ValueError('Singular or indefinite cross-tracer calibration')
    inv=np.linalg.inv(gram)
    beta=np.einsum('fij,fj->fi',inv,cross)
    residual=b[None,:,:]-np.einsum('gij,fj->fgi',A,beta)
    delta=np.einsum('fgi,fji->fgj',residual,inv)*train[:,:,None]
    np.testing.assert_allclose(delta.sum(axis=1),0.,atol=5.e-11)
    return beta,delta,gram,eig


@dataclass
class Calibration:
    blocks: np.ndarray
    train: np.ndarray
    counts: np.ndarray
    beta: np.ndarray
    delta: np.ndarray
    gram: np.ndarray
    eigen: np.ndarray
    A: np.ndarray
    b: np.ndarray
    def change(self,W):
        """W[f,m,p] is the coefficient of beta[f,p] in target moment m."""
        return np.einsum('fgj,fmj->gm',self.delta,W)
    def refit(self,change):
        weights=self.train*(1.+change[None,:])
        return fit_normal(self.A,self.b,weights)[0]


def calibrate(block,X,y,*,difference=None,buffer=12.,in_sample=False):
    """Centered regression. If supplied, difference is half the split map difference.

    Subtracting its self-product gives the symmetrized cross-Gram. No noise
    subtraction is applied to the primary ordinary least-squares calibration.
    """
    if not (np.isfinite(X).all() and np.isfinite(y).all()):
        raise ValueError('Missing calibration data')
    blocks,g,n=np.unique(block,return_inverse=True,return_counts=True)
    A,b,c=equations(X,y,g,n)
    if difference is not None:
        D,_,_=equations(difference,y,g,n)
        A-=D
    train=training(blocks,buffer,in_sample)
    beta,delta,gram,eig=fit_normal(A,b,train)
    return Calibration(blocks,train,n,beta,delta,gram,eig,A,b)


def gain(cal,block,X,y):
    """Held-out MSE reduction over a cell mean, divided by the within-cell base MSE."""
    cells,g,n=np.unique(block,return_inverse=True,return_counts=True)
    A,b,c=equations(X,y,g,n)
    k=folds(cells)
    theta=cal.beta[k]
    cross=(b*theta).sum(axis=1)
    fitted=np.einsum('gi,gij,gj->g',theta,A,theta)
    local=2.*cross-fitted
    value=local.sum()/c.sum()
    gradient=2.*(b-np.einsum('gij,gj->gi',A,theta))
    W=add(k,gradient,SECTORS)[:,None,:]
    u=cal.change(W).ravel()
    union=np.union1d(cells,cal.blocks)
    s=np.zeros(len(union))
    s[np.searchsorted(union,cells)]+=local-value*c
    s[np.searchsorted(union,cal.blocks)]+=u
    se=np.linalg.norm(s)/c.sum()*np.sqrt(len(s)/(len(s)-1))
    return dict(n=len(y),active=(n>1).sum(),blocks=len(union),gain=value,se=se,
                baseline=c.sum()/len(y),fit=fitted.sum()/len(y),
                correlation=cross.sum()/np.sqrt(c.sum()*fitted.sum()))


def weights(d):
    return d.net if hasattr(d,'net') else d.w/d.norm


@dataclass
class Prediction:
    names: list
    values: np.ndarray
    scores: np.ndarray
    blocks: np.ndarray
    direct: np.ndarray
    learned: np.ndarray
    def cov(self,indices=None):
        s=self.scores if indices is None else self.scores[:,indices]
        return s.T@s*len(s)/(len(s)-1)
    def index(self,key):
        return self.names.index(key)
    def se(self):
        return np.sqrt(self.cov().diagonal())


def predict(cal,d,a,X,actual=None,components=None,names=None):
    """Propagate any additive decomposition into observables and estimates.

    For the main case keep the terms by redshift. For arbitrary angular masks
    components are N x outcomes x tracers, contracted against sector coefficients.
    """
    cells=sky_blocks(a.ra.values,a.dec.values)
    k=folds(cells)
    w=weights(d)
    assert np.isfinite(X).all() and len(w)==len(a)==len(X)
    theta=cal.beta[k]
    full=(X*theta).sum(axis=1)
    base=add(k,X*w[:,None],SECTORS)
    if components is None:
        v=X*theta
        W=base[:,None,:]*np.eye(X.shape[1])[None,:,:]
    else:
        v=np.einsum('nmj,nj->nm',components,theta)
        W=add(k,components*w[:,None,None],SECTORS)
    if names is None:
        names=['z'+str(i) for i in range(v.shape[1])]
    columns=names+['predicted']
    u=np.column_stack([v,full])
    W=np.concatenate([W,base[:,None,:]],axis=1)
    if actual is not None:
        columns+=['actual','residual']
        u=np.column_stack([u,actual,actual-full])
        W=np.concatenate([W,np.zeros_like(base[:,None,:]),-base[:,None,:]],axis=1)
    f=d.evaluate(pd.DataFrame(u,columns=columns))
    blocks=np.union1d(cal.blocks,f.block)
    direct=np.zeros((len(blocks),len(columns)))
    learned=np.zeros_like(direct)
    direct[np.searchsorted(blocks,f.block)]=f.scores
    learned[np.searchsorted(blocks,cal.blocks)]=cal.change(W)
    return Prediction(columns,f.mean,direct+learned,blocks,direct,learned)
