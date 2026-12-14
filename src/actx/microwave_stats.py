"""Z50. Geographic contrasts with separate denominators for each directional test."""
import numpy as np
from . import registration_stats as rs,lattice_associations as a

REPS=9999
SIGNS=99999


def class_labels(t):
    """-1 means omit. For a class test, compare the mean for 0 with that for 1."""
    ab=~a.assignment(t.x.values,t.y.values)
    def native(v):
        return np.asarray([0,-1,1])[v.astype(int)%3]
    return ab.astype(int),native(t.x.values),native(t.y.values)


def compare(j,size,labels,values):
    """Locally balanced A and B totals or two arbitrary residue means."""
    keep=labels>=0
    if not np.isin(labels[keep],[0,1]).all():
        raise ValueError('binary labels')
    z=np.zeros((size,2,values.shape[1]+1))
    np.add.at(z,(j[keep],labels[keep]),np.column_stack([np.ones(keep.sum()),values[keep]]))
    p,q=z[:,:,0].T
    n=np.maximum(1.,p+q)
    # Each per-class mean uses the same overlap weight in a region.
    w=p*q/n
    left=z[:,0,1:]*(q/n)[:,None]
    right=z[:,1,1:]*(p/n)[:,None]
    return w,left-right,left,right


def total(j,size,values):
    v=np.zeros((size,values.shape[1]))
    np.add.at(v,j,values)
    return np.bincount(j,minlength=size),v,v,np.zeros_like(v)


def combine(block,parts):
    code,j=np.unique(block,return_inverse=True)
    sides=[]
    for group,value in parts:
        sides.append(total(j,len(code),value) if group is None else compare(j,len(code),group,value))
    w,s,p,q=[np.stack(x,axis=1) for x in zip(*sides)]
    ok=(w>0.).any(axis=1)
    if len(code)<3 or np.any(w.sum(axis=0)-w.max(axis=0)<=0.):
        raise ValueError('insufficient common support')
    return code[ok],w[ok],s[ok],p[ok],q[ok]


def estimate(w,s):
    """Sum a numerator and denominator over cells for each axis. Then average axes."""
    n=w.sum(axis=0)
    if np.any(n<=0.) or np.any(n-w<=0.):
        raise ValueError('ratio support')
    v=s.sum(axis=0)
    point=(v/n[:,None]).mean(axis=0)
    loo=((v-s)/(n-w)[:,:,None]).mean(axis=1)
    err=np.sqrt((len(w)-1.)*np.mean((loo-loo.mean(axis=0))**2,axis=0))
    return point,err,loo


def infer(w,s):
    """Fix observed denominators for the sign test, refit for every bootstrap."""
    additive=(s/w.sum(axis=0)[None,:,None]).mean(axis=1)
    norm=np.linalg.norm(additive,axis=0)
    if (norm==0.).any():
        raise ValueError('zero variation')
    prob=rs.sign(additive/norm,n=SIGNS)
    rng=np.random.default_rng(832501)
    boot=[]
    n=len(w)
    for i in range(0,REPS,500):
        k=rng.multinomial(n,np.full(n,1./n),min(500,REPS-i))
        z=k@w
        if (z<=0.).any():
            raise ValueError('bootstrap support')
        v=(k@s.reshape(n,-1)).reshape(len(k),*s.shape[1:])
        boot.extend((v/z[:,:,None]).mean(axis=1))
    return prob,np.percentile(boot,[2.5,97.5],axis=0)


def table(block,parts,primary=0):
    b,w,s,left,right=combine(block,parts)
    mean,se,loo=estimate(w,s)
    p,ps,_=estimate(w,left)
    q,qs,_=estimate(w,right)
    np.testing.assert_allclose(mean,p-q,atol=1.e-11)
    if primary:
        prob,interval=infer(w,s[:,:,:primary])
    rows=[]
    for i in range(len(mean)):
        row=dict(blocks=len(w),weight1=w[:,0].sum(),weight2=w[:,-1].sum(),
           value=mean[i],se=se[i],left=p[i],right=q[i],left_se=ps[i],right_se=qs[i],
           low=loo[:,i].min(),high=loo[:,i].max())
        if i<primary:
            row.update(signs=SIGNS,p=prob[i],draws=REPS,lo95=interval[0,i],hi95=interval[1,i])
        rows.append(row)
    return rows,(b,w,s)
