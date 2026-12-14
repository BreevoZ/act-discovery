"""Z119. Predict pixel phase aliasing of a sampled normal equation."""
from math import factorial
import numpy as np
import pandas as pd
from scipy.special import roots_legendre,j0,eval_laguerre
from . import act_filter_phase as p

a,b=p.a,p.b


def analytic(k):
    """Products involving at least one Gaussian on the unbounded plane."""
    polys=[np.ones(1),np.array([-2.,1.])]+[
        np.polynomial.laguerre.lag2poly(np.eye(5)[j]) for j in range(2,5)]+[np.ones(1)]
    out=np.zeros((6,6))
    for i in range(5):
        for j in range(i,6):
            alpha=.5 if j==5 else 1.
            z=(a.SIGMA*k)**2/(4.*alpha)
            c=np.convolve(polys[i],polys[j])
            val=sum(float(x)*factorial(m)*eval_laguerre(m,z)/alpha**(m+1)
                    for m,x in enumerate(c))
            out[i,j]=out[j,i]=np.pi*a.SIGMA**2*np.exp(-z)*val
    return out


def integral(edge,n=160):
    """Piecewise Gaussian quadrature on the physical cap, area in square arcmin."""
    x,w=roots_legendre(n)
    knots=np.array([0.,a.CAP-edge,a.CAP]) if edge else np.array([0.,a.CAP])
    width=.5*np.diff(knots)[:,None]
    r=(knots[:-1,None]+(x+1.)*width).ravel()
    wt=2.*np.pi*r*(width*w).ravel()
    if edge:
        wt*=b.taper(r/a.CAP,edge/a.CAP)
    h=a.basis(r)
    target=np.column_stack([b.radial(r,limit)[:,0] for limit in p.CUT])
    def freq(k):
        left=h.T*(wt*j0(k*r))
        return left@h,left@target
    return freq


def prediction(coeff,freq,step=.5,harmonic=1):
    """Decompose each predicted cosine into RHS, Gram submatrix and boundary terms."""
    k=2.*np.pi*harmonic/step
    g,r=freq(0.)
    g1,r1=freq(k)
    v=np.column_stack([coeff,np.zeros(len(coeff))])
    c=np.linalg.solve(g,r)
    left=np.linalg.solve(g.T,v.T).T
    mean=np.diag(v@c)
    def gram(m):
        return -2.*np.diag(left@m@c)
    rhs=2.*np.diag(left@r1)
    all_g=gram(g1)
    full=analytic(k)
    sub=g1.copy()
    sub[5,:]=sub[:,5]=0.
    full[5,:]=full[:,5]=0.
    core=gram(full)
    edge=gram(sub-full)
    constant=gram(g1-sub)
    np.testing.assert_allclose(core+edge+constant,all_g,atol=1.e-13)
    term=-2.*left[:,:,None]*g1[None,:,:]*c.T[:,None,:]
    np.testing.assert_allclose(term.sum(axis=(1,2)),all_g,atol=1.e-13)
    return dict(mean=mean,rhs=rhs,gram=all_g,core=core,cut=edge,constant=constant,
                predicted=all_g+rhs),term


def totals(df):
    y=df.sort_values('x')
    phi=2.*np.pi*y.x.values
    if len(y)!=32:
        raise ValueError('phase grid')
    x=y['mean'].values
    return np.array([2.*(np.cos(j*phi)@x)/len(x) for j in range(1,9)]),x.mean(),x.std()


def run():
    curves=pd.read_csv(a.ROOT/'results/act_filter_phase_curve.csv')
    fold=pd.read_csv(a.ROOT/'results/act_filter_fold.csv')
    rows,detail=[],[]
    for edge in p.TAPER:
        freq=integral(edge)
        check=integral(edge,237)
        for area in p.f.AREAS:
            coeff=p.coefficients(fold,area)
            masks=(curves.area==area)&(curves.taper==edge)&(curves.axis=='y')
            data=[totals(curves[masks&(curves.layer==key)]) for key in a.MAPS]
            for h in range(1,9):
                parts,term=prediction(coeff,freq,harmonic=h)
                high,_=prediction(coeff,check,harmonic=h)
                for key in parts:
                    np.testing.assert_allclose(parts[key],high[key],atol=3.e-11,rtol=0.)
                for j,name in enumerate(a.MAPS):
                    coef,mean,sd=data[j]
                    seen=coef[h-1]
                    central=parts['predicted'][j]
                    info=dict(area=area,layer=name,taper=edge,mode=h)
                    row=dict(**info,actual=seen,observed_mean=mean,observed_sd=sd,
                       residual=seen-central,relative=abs((seen-central)/seen),
                       share=.5*seen**2/sd**2,primary=int(j==3 and edge==0. and h==1),
                       **{k:x[j] for k,x in parts.items()})
                    rows.append(row)
                    if h==1:
                        for m,n in np.ndindex(6,6):
                            detail.append(dict(**info,row=m,col=n,value=term[j,m,n]))
    a.write('alias_main',rows)
    a.write('alias_terms',detail)
    x=pd.DataFrame(rows)
    print(x[(x['mode']==1)&((x.taper==0.)|(x.layer=='triple'))].round(7).to_string(index=False))


if __name__=='__main__':
    run()
