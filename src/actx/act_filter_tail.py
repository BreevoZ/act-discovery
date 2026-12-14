"""Z124. Off-diagonal control of broad-band stack variance to arbitrary degree."""
from math import sqrt
import numpy as np
from scipy.special import eval_jacobi
from . import act_filter_stack as s

a,f,k=s.a,s.f,s.k
KAPPA=np.sqrt(6.)
LOW=32


def xyz(loc):
    t,g=loc.T
    return np.column_stack([np.sin(t)*np.cos(g),np.sin(t)*np.sin(g),np.cos(t)])


def kernel(n,x):
    """Sum of the first n Legendre polynomials with multiplicity."""
    if n==0:
        return np.zeros_like(x)
    d=.5*(n+1)*eval_jacobi(n-1,1.,1.,x)
    if n>1:
        d+=.5*n*eval_jacobi(n-2,1.,1.,x)
    return d


def bounds(n,sine):
    if n<1 or np.any((sine<0.)|(sine>1.)):
        raise ValueError('kernel domain')
    positive=sine>0.
    far=np.divide(KAPPA*sqrt(n),sine**1.5,out=np.full_like(sine,np.inf,dtype=float),where=positive)
    return np.minimum(n*n,far)


def check():
    rows=[]
    for n in [1,2,3,4,5,8,19,32,33,98,257,846,1024,4096]:
        th=np.unique(np.r_[np.linspace(0.,np.pi,1101),np.geomspace(1.e-7,1.,351),
                         np.pi-np.geomspace(1.e-7,1.,351),np.arcsin(1./n)])
        x=np.cos(th)
        din=kernel(n,x)
        # Direct three-term recursion, with no derivatives.
        prev=np.ones_like(x)
        cur=x.copy()
        val=prev.copy()
        for j in range(1,n):
            val+=(2*j+1)*cur
            prev,cur=cur,((2*j+1)*x*cur-j*prev)/(j+1)
        cap=bounds(n,np.sin(th))
        err=np.max(abs(din-val)/cap)
        frac=np.max(abs(din)/cap)
        if err>2.e-6 or frac>1.+2.e-8:
            raise ArithmeticError('angular kernel')
        rows.append(dict(n=n,points=len(x),check=err,ratio=frac,
              scaled=np.max(abs(din)*np.sin(th)**1.5/np.sqrt(n))))
    return rows


def threshold(D,T,fraction=.5):
    """A safe integer beyond which every band with a/b <= fraction passes."""
    if D<=0. or T<0. or not 0.<=fraction<1.:
        raise ValueError('variance margin')
    z=(KAPPA*(1.+sqrt(fraction))*T/((1.-fraction**2)*D))**(2./3.)
    return max(1,int(np.floor(z))+1)


def tail(loc,y,chunk=160,target=1.):
    """Finite sample, ordered off-diagonal sum using spherical chord products."""
    if y.shape!=(len(loc),2) or not np.isfinite(y).all() or target<=0.:
        raise ValueError('amplitudes')
    x=xyz(loc)
    u,v=y.T
    coeff=k.BASE*target
    ap=u@u
    trial=v@v
    margin=coeff*ap-trial
    if margin<=0.:
        raise ValueError('no high-degree diagonal gain')
    out=np.zeros(4,np.longdouble)
    minimum=1.
    # ||x-y|| ||x+y|| / 2 for stable close and near-antipodal distances.
    for lo in range(0,len(x),chunk):
        hi=min(len(x),lo+chunk)
        z=x[lo:hi]
        neg=np.zeros((len(z),hi))
        pos=np.zeros_like(neg)
        for j in range(3):
            neg+=(z[:,j,None]-x[:hi,j])**2
            pos+=(z[:,j,None]+x[:hi,j])**2
        i,l=np.tril_indices(len(z),lo-1,m=hi)
        sine=np.sqrt(neg[i,l]*pos[i,l])*.5
        if len(i)==0:
            continue
        minimum=min(minimum,sine.min())
        if minimum<1.e-10:
            raise ValueError('duplicate or antipode')
        jj=i+lo
        factor=2./(sine*np.sqrt(sine))
        base=u[jj]*u[l]
        value=v[jj]*v[l]
        out+=np.array([abs(coeff*base-value)@factor,abs(base)@factor,abs(value)@factor,len(i)])
    t,ta,tv,pairs=out.astype(float)
    assert pairs==len(x)*(len(x)-1)//2
    cut=threshold(margin,t)
    return dict(sites=len(x),pairs=int(pairs),nearest=minimum,A=ap,V=trial,margin=margin,T=t,
        TA=ta,TV=tv,cut=cut,loose=threshold(margin,coeff*ta+tv),
        pad=threshold(margin*.999,t*1.001),target=target)


def observed(data,area,j):
    panel=f.panel(data,area,j)
    frame=s.frame(data,area,panel)
    co,_=s.r.tables(area,a.MAPS[j])
    return frame.inputs(frame.values(co[:,0]),'main')


def run():
    stats=check()
    data=a.collect()
    records=[]
    for area in f.AREAS:
        for j in range(2):
            loc,y=observed(data,area,j)
            val=tail(loc,y)
            # Compare an alternate implementation on a distributed subsample.
            sel=np.linspace(0,len(y)-1,307,dtype=int)
            h=tail(loc[sel],y[sel],chunk=19)
            x=xyz(loc[sel])
            m=np.linalg.norm(np.cross(x[None],x[:,None]),axis=2)
            i,jj=np.triu_indices(len(x),1)
            u,v=y[sel].T
            explicit=2.*np.sum(abs(k.BASE*u[i]*u[jj]-v[i]*v[jj])/m[i,jj]**1.5)
            np.testing.assert_allclose(explicit,h['T'],rtol=5.e-12,atol=1.e-14)
            records.append(dict(area=area,layer=a.MAPS[j],**val,rel_check=abs(explicit/h['T']-1.)))
            print(records[-1],flush=True)
    a.write('tail_kernel',stats)
    a.write('tail_budget',records)


if __name__=='__main__':
    run()
