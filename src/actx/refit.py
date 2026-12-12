"""Block bootstrap including neighbor amplitude fits and paired response contrasts.

The five geographic divisions and their buffers remain fixed. The target and
training samples both change multiplicity when a block is resampled. The
fiducial radial mixture, constructed from the survey monopole, stays fixed.
"""
import numpy as np
import pandas as pd
from .fetch import DERIVED,ROOT
from .crowding import classes,weights
from .superposition import combined,folds,residual_ratio
from .measure import read_sample
from .higher_analysis import data
from .response_ratio import signal
from .photons import read
from .inference import weight,group_sum

SAMPLES=19999


def gains(exposures,train,X,T,w,block):
    """Per-replicate gains on training data, for each fold and each spin."""
    A=w[:,None]*(X*T.conj()).real
    B=w[:,None]*abs(T)**2
    def resampled(F):
        # Axes after summing over blocks are [replicate, fold, mode].
        z=group_sum(train.T[:,:,None]*F[:,None,:],block)
        return (exposures@z.reshape((len(z),-1))).reshape((len(exposures),*z.shape[1:]))
    return resampled(A)/resampled(B)


def coef(d,x,y,u,v):
    """Six monomials of the gains (1,gx,gx²,gy,gx gy,gx² gy)."""
    a=np.column_stack([d.A.values,-2*(d.x.values*x.conj()).real,abs(x)**2])
    b=np.column_stack([d.B.values,-d.rx.values*x.conj()-d.x.values.conj()*u,u*x.conj()])
    n=np.c_[d.y.values[:,None]*b,-y[:,None]*b].real
    den=np.c_[d.ry.values[:,None]*a,-v[:,None]*a]
    return n,den


def evaluate(exposures,block,fold,w,coeff,factor):
    """Evaluate a polynomial score for every bootstrap resample."""
    select=(np.arange(factor.shape[1])==fold[:,None])
    s=group_sum((select*w[:,None])[:,:,None]*coeff[:,None,:],block)
    obs=(exposures@s.reshape(len(s),-1)).reshape(factor.shape)
    return np.sum(obs*factor,axis=(1,2))/(exposures@group_sum(w,block))


def summary(z,tag,**other):
    x=z[1:]
    return dict(stat=tag,value=z[0],se=x.std(ddof=1),mean=x.mean(),left=np.quantile(x,.025),
                right=np.quantile(x,.975),negative=np.mean(x<=0),**other)


def analysis(a,b,X,Y,base,projection,groups,scheme,ww,tab,draws=SAMPLES):
    block=b.block.values
    ng=len(np.unique(block))
    rng=np.random.default_rng(29702)
    reps=np.r_[np.ones((1,ng)),rng.multinomial(ng,np.ones(ng)/ng,size=draws)]
    f,tr=folds(b)
    xp,yp,rx,ry=(z[b.index] for z in projection)
    w=weight(b)
    if scheme=='conditional':
        w=w*b.CTS500.values/tab.n_used.values[b.index]
    wq=ww[scheme][b.index]
    sx=gains(reps,tr,X,xp,w,block)
    sy=gains(reps,tr,Y,yp,w,block)
    rows=[]
    for j in range(4):
        gx,gy=sx[:,:,j],sy[:,:,j]
        x,y,v,u=X[:,j],Y[:,j],xp[:,j],yp[:,j]
        terms=np.column_stack([x.conj()*y,-v.conj()*y,-x.conj()*u,v.conj()*u]).real
        factor=np.stack([np.ones_like(gx),gx,gy,gx*gy],axis=-1)
        val=evaluate(reps,block,f,w,terms,factor)
        raw=(reps@group_sum(w*terms[:,0],block))/(reps@group_sum(w,block))
        np.testing.assert_allclose(val[0],np.average(((x-gx[0,f]*v).conj()*(y-gy[0,f]*u)).real,weights=w))
        rows.append(summary(val,'residual_'+str(j+1)))
        rows.append(summary(raw-val,'removed_'+str(j+1)))
    gx,gy=sx[:,:,1],sy[:,:,1]
    factor=np.stack([np.ones_like(gx),gx,gx**2,gy,gx*gy,gx**2*gy],axis=-1)
    n,d=coef(base,xp[:,1],yp[:,1],rx,ry)
    numer=evaluate(reps,block,f,wq,n,factor)
    denom=evaluate(reps,block,f,wq,d,factor)
    truth=residual_ratio(base,xp[:,1]*gx[0,f],yp[:,1]*gy[0,f],rx*gx[0,f],ry*gy[0,f])
    np.testing.assert_allclose([numer[0],denom[0]],[np.average(z.real,weights=wq) for z in truth])
    rows.append(summary(numer,'residual_N'))
    rows.append(summary(denom,'residual_D'))
    rows.append(summary(numer-denom,'residual_unit'))
    rows.append(summary(numer/denom,'residual_alpha',bad_d=np.mean(denom[1:]<=0)))
    alpha={}
    nonpos={}
    for label in ['all','inside','outside','isolated','compatible','discordant']:
        u=wq*groups[label][b.index]
        N=reps@group_sum(u*base.N.values.real,block)
        D=reps@group_sum(u*base.D.values,block)
        alpha[label]=N/D
        nonpos[label]=D<=0
    for i,j in [('inside','outside'),('inside','isolated'),('compatible','isolated'),('discordant','isolated'),
                ('all','isolated'),('all','outside')]:
        rows.append(summary(alpha[i]-alpha[j],i+'_minus_'+j,bad_d=np.mean((nonpos[i]|nonpos[j])[1:])))
    return pd.DataFrame(rows).assign(weight=scheme)


def main():
    a=read_sample()
    b,X,_,_,Y=data(a)
    t=read(a)
    p=pd.read_csv(DERIVED/'neighbor_properties.csv',float_precision='round_trip')
    s=np.load(DERIVED/'radial_neighbors.npz')
    assert np.array_equal(p.index[p.good],s['ix']) and np.array_equal(p.DETUID,a.DETUID.values[p.i])
    proj=combined(a,p,[s[k] for k in ['X','Y','rx','ry']])
    d=signal(a,emp='catalog').loc[b.index]
    ww=weights(a,t)
    g=classes(a,p)
    out=pd.concat([analysis(a,b,X,Y,d,proj,g,k,ww,t) for k in ww])
    out.to_csv(ROOT/'results/projection_bootstrap.csv',index=False,float_format='%.10g')
    print(out.round(7).to_string(index=False))


if __name__=='__main__':
    main()
