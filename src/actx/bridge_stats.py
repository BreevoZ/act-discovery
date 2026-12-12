"""Stratified midpoint contrasts with geographic cluster scores and refitted bootstrap."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .inference import group_sum,random_sign_p,holm
from .measure import sky_blocks
from .bridge_measure import pairs,load
from .fetch import ROOT,DERIVED


def strata(p,how='default'):
    m=np.sqrt(p.massa.values*p.massb.values)
    if how=='none':
        return np.zeros(len(p),int)
    d=[(p.eta.values,[2.,3.]),(p.z.values,[.3,.5]),(p.sep.values,[12.,18.,28.]),(m,[.8,1.3])]
    if how=='dense':
        d=[(p.eta.values,[1.7,2.2,2.7,3.2,3.6]),(p.z.values,[.25,.35,.45,.55]),
           (p.sep.values,[10.,14.,20.,26.,36.]),(m,[.7,.9,1.3,1.8])]
    ix=np.zeros(len(p),int)
    for v,cut in d:
        ix=ix*(len(cut)+1)+np.searchsorted(cut,v,side='right')
    return ix


def cell_means(cell,w,Y):
    return group_sum(w[:,None]*Y,cell)


def moments(cell,near,w,Y):
    """Per-cell totals with dimension (cell,2,1+n_columns)."""
    v=np.column_stack([w,w[:,None]*Y])
    return group_sum(np.stack([v*near[:,None],v*(~near[:,None])],axis=1),cell)


def totals(M):
    """Ratio and its two terms from counts of all strata, including empty cells."""
    a,b=M[...,0,0],M[...,1,0]
    den=np.where(a+b>0,a+b,1.)
    u=b/den
    v=a/den
    d=(a*u).sum(axis=-1)
    n=(M[...,0,1:]*u[...,None]).sum(axis=-2)/d[...,None]
    f=(M[...,1,1:]*v[...,None]).sum(axis=-2)/d[...,None]
    return n-f,n,f,d


def scores(cell,near,w,Y):
    """Derivative with respect to a fractional change to each individual pair weight."""
    M=moments(cell,near,w,Y)
    obs,n,f,d=totals(M)
    a,b=M[cell,0,0],M[cell,1,0]
    mn=M[cell,0,1:]/np.where(a>0,a,1)[:,None]
    mf=M[cell,1,1:]/np.where(b>0,b,1)[:,None]
    gain=np.where(near,b,a)/(a+b)
    scale=w*gain/d
    residual=np.where(near[:,None],Y-mn,mf-Y)
    s=scale[:,None]*(residual+gain[:,None]*(mn-mf-obs))
    np.testing.assert_allclose(s.sum(axis=0),0,atol=2.e-10)
    return obs,n,f,scale,s


def resample(cell,near,w,Y,block,draws=9999,seed=450011):
    """Resample geographic blocks. Recompute fractional weights from the new strata."""
    rng=np.random.default_rng(seed)
    v=np.column_stack([w,w[:,None]*Y])
    levels,blk=np.unique(block,return_inverse=True)
    n=len(levels)
    nt=cell.max()+1
    sums=np.zeros((n,nt,2,v.shape[1]))
    np.add.at(sums,(blk,cell,(~near).astype(int)),v)
    flat=sums.reshape((n,-1))
    all_rows=[]
    for j in range(0,draws,512):
        samples=rng.multinomial(n,np.full(n,1/n),min(draws-j,512))
        tab=(samples@flat).reshape((-1,*sums.shape[1:]))
        all_rows.append(totals(tab)[0])
    leave=totals(sums.sum(axis=0)-sums)[0]
    return np.vstack(all_rows),leave


def stats(p,V,tag='primary',method='default',equal=False,lower=0.,upper=1500.,side=(6000.,12000.),
          eta=(1.,4.),width=6.,offset=0.,sel=None,full=False,custom=None):
    dv=abs(p.dv.values)
    group=(dv>=lower)&(dv<upper)
    control=(dv>=side[0])&(dv<side[1])
    both=(group|control)&p.eta.between(*eta).values
    if sel is not None:
        both&=np.asarray(sel,bool)
    b=p[both]
    near=group[both]
    assert np.all(~near==control[both])
    cell=np.unique(strata(b,method),return_inverse=True)[1]
    w=np.minimum(3.,np.sqrt(b.massa.values*b.massb.values))
    if equal:
        w=np.ones_like(w)
    if custom is not None:
        w=np.asarray(custom)[both]
    block=sky_blocks(b.ra.values,b.dec.values,width,offset)
    Y=np.asarray(V)[both]
    obs,n,f,scale,s=scores(cell,near,w,Y)
    supported=scale>0
    z=group_sum(s[supported],block[supported])
    ng=len(z)
    cov=z.T@z*ng/(ng-1)
    se=np.sqrt(np.diag(cov))
    zval=np.divide(obs,se,out=np.full_like(obs,np.nan),where=se>0)
    pval=2*t.sf(abs(zval),ng-1)
    all_rows=[]
    if full:
        bootstrap,leave=resample(cell,near,w,Y,block,draws=19999)
        psign=random_sign_p(z+obs*group_sum(.5*scale[supported],block[supported])[:,None],99999,834428)
    for k,val in enumerate(obs):
        a=scale[near]
        u=scale[~near]
        item=dict(variant=tag,order=k+1,blocks=ng,nnear=near.sum(),nfar=(~near).sum(),
                  supported_near=(a>0).sum(),supported_far=(u>0).sum(),near_eff=1/(a@a),far_eff=1/(u@u),
                  near=n[k],far=f[k],difference=val,se=se[k],p=pval[k],
                  unweighted_near=Y[near,k].mean(),unweighted_far=Y[~near,k].mean())
        if full:
            item.update(boot_left=np.quantile(bootstrap[:,k],.025),boot_right=np.quantile(bootstrap[:,k],.975),
                        boot_se=bootstrap[:,k].std(ddof=1),leave_min=leave[:,k].min(),leave_max=leave[:,k].max(),
                        wild_score_p=psign[k],largest_score_share=np.max(z[:,k]**2)/(z[:,k]@z[:,k]))
        all_rows.append(item)
    extra=dict(keep=both,support=supported,cell=cell,near=near,w=w,weight=scale,score=s,block=block,cov=cov)
    return pd.DataFrame(all_rows),extra


def balance(p,s):
    b=p.loc[s['keep']]
    near=s['near']
    w=s['weight']
    out=[]
    for field in ['massa','massb','z','eta','sep','ta','tb','dec','Ngala','Ngalb']:
        x=b[field].values
        a,y=x[near],x[~near]
        r,t=w[near]@a,w[~near]@y
        out.append(dict(field=field,near_raw=a.mean(),side_raw=y.mean(),near=r,side=t,
                        standardized=(r-t)/np.sqrt(.5*(a.var()+y.var()))))
    return pd.DataFrame(out)


def main():
    p=pairs()
    v=load(p)
    a,s=stats(p,v[:,:,0],full=True)
    a.loc[[0,2],'holm_2']=holm(a.p.values[[0,2]])
    a.to_csv(ROOT/'results/bridge_primary.csv',index=False,float_format='%.11g')
    np.savez(DERIVED/'bridge_inference.npz',**s)
    c=balance(p,s)
    c.to_csv(ROOT/'results/bridge_balance.csv',index=False,float_format='%.10g')
    print(a.T.round(8).to_string(),flush=True)
    print(c.round(4).to_string(index=False),flush=True)


if __name__=='__main__':
    main()
