"""Direct X-ray–pressure angular covariance. Secondary partial moments use distinct photon indices."""
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from .higher_photons import q,VARIANTS
from .aperture import H,y_moments
from .inference import weight,phase,group_sum,random_sign_p,holm,summarize,ratio_se,block_draws
from .measure import read_sample,load,R,PRIMARY
from .paired import usable
from .fetch import ROOT,DERIVED


def angular_y(c):
    nodes,w=np.polynomial.legendre.leggauss(16)
    r=(np.arange(24)[:,None]+(nodes+1)/2)*H/24
    area=(w[None,:]*np.pi*H/24*r).ravel()
    r=r.ravel()
    window=q(r)*area[:,None]
    values=[]
    for m in range(1,5):
        v=c[:,:,m]
        interp=CubicSpline(np.r_[-R[2::-1],R],np.c_[(-1)**m*v[:,2::-1],v],axis=1)(r)
        values.append(interp@window[:,m-1])
    return np.stack(values,axis=1)


def data(a,label='baseline',key='y'):
    d=np.load(DERIVED/f'higher_{label}.npz')
    j=d['ix']
    assert np.array_equal(d['detuid'],a.DETUID.values[j])
    keep=np.ones(len(j),bool)
    if label in ('detect','opt'):
        keep=usable(a,label)[j]
        key='y_'+label
    ix=j[keep]
    c=load(key,a)[ix]
    b=a.loc[ix]
    Y=angular_y(c)
    if key=='y':
        np.testing.assert_allclose(Y[:,1],y_moments(b,c)[0],atol=1.e-10)
    return b,d['X'][keep],d['A'][keep],d['L'][keep],Y


def stats(a,x,power,Y,label,how='count',main=False):
    block=a.block.values
    w=weight(a,how)
    rows=[]
    for j,name in enumerate(PRIMARY):
        X=x[:,j]
        y=Y[:,j]
        z=y*X.conj()
        u=summarize(z.real,w,block,draws=9999 if main else 0)
        u['cross'],u['cross_se']=ratio_se(w*z.imag,w,block)
        u['x_power'],u['x_power_se']=ratio_se(w*power[:,j],w,block)
        u['x_raw']=np.average(abs(X)**2,weights=w)
        u['y_power']=np.average(abs(y)**2,weights=w)
        p=phase(a,name)
        u['catalog_x'],u['catalog_x_se']=ratio_se(w*(X*p.conj()).real,w,block)
        u['catalog_y'],u['catalog_y_se']=ratio_se(w*(y*p.conj()).real,w,block)
        if main:
            u['p']=random_sign_p(group_sum(w*z.real,block),199999,seed=62097)
            u['cross_p']=random_sign_p(group_sum(w*z.imag,block),199999,seed=11914)
        rows.append(dict(variant=label,m=j+1,**u))
    return rows


def partial(a,X,A,L,Y):
    """Project out a single lower-mode product, with calibration estimated across the sample."""
    rows=[]
    w=weight(a)
    for i in [0,1]:
        low,overlap,norm=L[:,i,:].T
        z=Y[:,i+2]*X[:,i+2].conj()
        lower=Y[:,i+2]*low.conj()
        P=A[:,i+2]
        mat=np.column_stack([z,lower,overlap,norm.real,P,np.ones(len(w))])
        summ=group_sum(w[:,None]*mat,a.block.values)
        def reduce(total):
            t=total/total[...,5:6]
            val,cc,xy,ll,xx,_=np.moveaxis(t,-1,0)
            return np.stack([val.real,cc.real,xy.real,ll.real,xx.real,(val-cc*xy/ll).real,
                             (xx-abs(xy)**2/ll).real],axis=-1)
        obs=reduce(summ.sum(axis=0))
        draws=reduce(block_draws(summ,draws=9999,seed=1440,sign=False))
        out=dict(m=i+3,n=len(w),fraction_lower_unresolved=np.mean(draws[:,3]<=0),
                 fraction_resid_unresolved=np.mean(draws[:,6]<=0))
        for j,k in enumerate(['total','with_lower','overlap','lower_power','x_power','resid','residual_power']):
            out[k]=obs[j]
            out[k+'_low'],out[k+'_high']=np.quantile(draws[:,j],[.025,.975])
        rows.append(out)
    return pd.DataFrame(rows)


def main():
    a=read_sample()
    b,X,A,L,Y=data(a)
    rows=stats(b,X,A,Y,'all',main=True)
    rows+=stats(b,X,A,Y,'equal',how='equal')
    t=partial(b,X,A,L,Y)
    t.to_csv(ROOT/'results/angular_partial.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(rows[:4])[['m','mean','se','cross','cross_se','p','x_power','x_power_se']].round(8).to_string(index=False),flush=True)
    pair=pd.read_csv(DERIVED/'crossmatch.csv').loc[b.index]
    for label,use in [('bright',b.CTS500>=200),('faint',b.CTS500<200),('large',b.theta>=5),
                      ('small',b.theta<5),('isolated',pair.isolated),('no_match',~pair.near_ACT),
                      ('act_match',pair.near_ACT),('clean',pair.inpaint_clean&pair.source_clean_2r),
                      ('dev',~b.holdout),('test',b.holdout)]:
        use=use.values
        rows+=stats(b[use],X[use],A[use],Y[use],label)
    for label in VARIANTS[1:]:
        c,x,ax,_,y=data(a,label)
        rows+=stats(c,x,ax,y,label)
        use=c.index.isin(b.index)
        rows+=stats(c[use],x[use],ax[use],y[use],'paired_'+label)
        use=b.index.isin(c.index)
        rows+=stats(b[use],X[use],A[use],Y[use],'base_for_'+label)
    for key in ['y4','cib','cib2','cib4','tsznull','y_cubic']:
        c,x,ax,_,y=data(a,key=key)
        rows+=stats(c,x,ax,y,key)
    out=pd.DataFrame(rows)
    sel=(out.variant=='all')&(out.m>2)
    out.loc[sel,'holm_2']=holm(out.loc[sel,'p'])
    out.to_csv(ROOT/'results/angular_cross.csv',index=False,float_format='%.10g')
    print(out.loc[sel,['m','p','holm_2']].to_string(index=False))


if __name__=='__main__':
    main()
