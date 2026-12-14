"""Z62c. Cross-footprint prediction and noncoincident angular references."""
import numpy as np
import pandas as pd
from . import radio_rotation as a

c,d,r,rs=a.c,a.d,a.r,a.rs
COARSE=np.array([2.1,10.])
FINE=np.array([.5,1.,1.5,2.1,2.5,3.,3.5,4.,5.,6.,8.,10.])


def totals(cell,idx,ncol,columns):
    """Sufficient sums for regression, including one full and all delete-one samples."""
    unique,loc=np.unique(cell,return_inverse=True)
    j=loc*ncol+idx
    matrix=np.stack([np.bincount(j,weights=q.astype(float),minlength=len(unique)*ncol)
                 for q in columns],axis=1).reshape(len(unique),ncol,len(columns))
    total=matrix.sum(axis=0)
    return np.concatenate([total[None],total-matrix])


def fit(cell,radius,x,y,obs,train,test,vd,va,edges,slope):
    """OLS fits in distance bins. Use no veto label for training."""
    group=np.searchsorted(edges,radius)
    if group.max()>=len(edges) or (radius<0.).any() or (train&test).any():
        raise ValueError('support')
    h=train|test
    td,ta=test&vd,test&va
    cols=[train,train*x,train*x*x,train*y,train*x*y,test,td,ta,test*x,test*x*x,
          test*y,test*y*y,test*x*y,td*x,ta*x,td*y,ta*y,td*obs,ta*obs]
    raw=totals(cell[h],group[h],len(edges),[k[h] for k in cols])
    (n,s,q,b,f,m,md,ma,sx,qx,by,yy,yx,xd,xa,yd,ya,od,oa)=np.moveaxis(raw,-1,0)
    if np.any(n<2.) or np.any(md.sum(axis=1)*ma.sum(axis=1)<=0.):
        raise ValueError('insufficient training or selection')
    if slope:
        if np.any(q-s*s/n<1.e-5):
            raise ValueError('singular fit')
        beta=(f-s*b/n)/(q-s*s/n)
    else:
        beta=np.zeros_like(n)
    intercept=(b-s*beta)/n
    def exchange(xd,xa):
        return xd.sum(axis=1)/md.sum(axis=1)-xa.sum(axis=1)/ma.sum(axis=1)
    pred=exchange(md*intercept+xd*beta,ma*intercept+xa*beta)
    observed=exchange(od,oa)
    background=exchange(yd,ya)
    mse=(yy+m*intercept**2+qx*beta**2+2.*(intercept*(beta*sx-by)-beta*yx)).sum(axis=1)/m.sum(axis=1)
    if np.min(mse)<-1.e-9:
        raise ArithmeticError('residual norm')
    return dict(O=observed,B=background,pred=pred,B_residual=background-pred,
                O_residual=observed-pred,rmse=np.sqrt(np.maximum(mse,0.))),dict(
                n=n[0],m=m[0],qd=s[0]/n[0],profile=b[0]/n[0],alpha=intercept[0],
                beta=beta[0],test_profile=by[0]/np.maximum(m[0],1.),
                d_count=md[0],a_count=ma[0],smallest=n.min(axis=0))


def summary(x):
    return dict(blocks=len(x)-1,value=x[0],se=np.sqrt(len(x)-2.)*x[1:].std(),
                lo_delete=x[1:].min(),hi_delete=x[1:].max())


def transfer(t,v,y,obs):
    x=t.score.values
    sides=t.west.values
    cid=t.center.values
    rows=[]
    coefficients=[]
    for tag,side in [('east',~sides),('west',sides)]:
        other=~side&~np.isin(cid,cid[side])
        for variant,use in [('main',np.ones(len(t),bool)),('no_high',x<=12.),
                   ('clean',t.clean.values),('no_mutual',~t.mutual.values)]:
            train,test=other&use,side&use
            if len(np.intersect1d(cid[train],cid[test])):
                raise ArithmeticError('common cluster')
            for model,edges,slope in [('two',COARSE,False),('radius',FINE,False),('score',FINE,True)]:
                label=dict(sample=tag,variant=variant,model=model)
                result,profile=fit(t.block.values,t.r.values,x,y,obs,train,test,
                                   v[:,1],v[:,2],edges,slope)
                for key,val in result.items():
                    rows.append(dict(**label,train=train.sum(),test=test.sum(),
                           train_n=len(np.unique(cid[train])),test_n=len(np.unique(cid[test])),
                           min_train=profile['n'].min(),outcome=key,**summary(val)))
                for i,edge in enumerate(edges):
                    coefficients.append(dict(**label,edge=edge,**{k:v[i] for k,v in profile.items()}))
    return rows,coefficients

def comparison(v0,y0,v,y,ok):
    """Rings with independent angles, with distinct angles and with paired even/odd means."""
    base=a.estimates(v0,y0[:,None],v,y[:,:,None],ok)
    n=ok.sum(axis=1)
    if n.min()<2:
        raise ValueError('need distinct angles')
    h,u=base[:,2],base[:,3]
    distinct=u-(h-u)/(n-1.)[:,None,None]
    parity=np.arange(ok.shape[1])%2
    together=np.zeros_like(h)
    good=np.ones(len(ok),bool)
    for k in [0,1]:
        i,j=ok&(parity==k),ok&(parity!=k)
        q=j.sum(axis=1)
        good&=q>0
        other=(j*y).sum(axis=1)/np.maximum(q,1.)
        avg=(i[:,:,None]&v).sum(axis=1)/n[:,None]
        together[:,:,0]+=avg
        together[:,:,1]+=avg*other[:,None]
    np.testing.assert_allclose(together[:,:,0],h[:,:,0])
    return np.concatenate([base,distinct[:,None],together[:,None]],axis=1),good


def angles(t,v0,y0,v,y,keep,tag,subset):
    x,pair=comparison(v0,y0,v,y,keep)
    out=[]
    for name,allowed in [('all',np.ones(len(t),bool)),('both_parities',pair)]:
        i=subset&allowed
        b,_,s=rs.counts(t.block.values[i],x[i])
        overall=s.sum(axis=0)
        sums=np.concatenate([overall[None],overall-s])
        f=sums[...,1]/sums[...,0]
        o,bg,h,u,du,pu=(f[:,:,1]-f[:,:,2]).T
        values={'O-H':o-h,'B-U':bg-u,'O-B':o-bg,'H-U':h-u,
                'paired':(o-bg)-(h-u),'distinct':h-du,'paired_distinct':(o-bg)-(h-du)}
        if name=='both_parities':
            values.update(alternate=h-pu,paired_alternate=o-bg-(h-pu))
        for k,val in values.items():
            out.append(dict(sample=tag,variant=name,anchors=i.sum(),outcome=k,**summary(val)))
    return out


def run():
    t,bits,y,ctrl=a.inputs()
    j=d.MAIN
    main=(ctrl['valid'].sum(axis=1)>=8)&(t.catalog.values=='ACT')
    t=t[main].reset_index(drop=True)
    with c.catalog.table('act') as act:
        t['score']=act['fixed_SNR'].astype(float)[t.center.values]
        t['clean']=act['flags'][t.center.values]==0
    v0=a.survival(bits[main],j)
    obs=y[main,0,j]
    v=a.survival(ctrl['bits'][main],j)
    field=ctrl['field'][main,:,0,j].astype(float)
    ok=ctrl['valid'][main]
    target=(ok*field).sum(axis=1)/ok.sum(axis=1)
    rows,profile=transfer(t,v0,target,obs)
    angular=[]
    for tag,side in [('east',~t.west.values),('west',t.west.values),('ACT',np.ones(len(t),bool))]:
        angular.extend(angles(t,v0,obs,v,field,ok,tag,side))
    ref=pd.read_csv(c.o.ROOT/'results'/'radio_rotation_main.csv')
    for s in rows+angular:
        if s['outcome'] in ['O','B','O-B','H-U'] and s['variant'] in ['main','all']:
            sub=ref[(ref['sample']==s['sample'])&(ref['case']==s['outcome'])&
                    (ref['map']=='y4')&(ref['stage']=='exchange')&(ref.radius==2.1)]
            np.testing.assert_allclose(s['value'],sub.value.item(),rtol=0.,atol=1.e-10)
    print(pd.DataFrame([s for s in rows if s['variant']=='main' and s['outcome'] in
                ['pred','B_residual']]).to_string(index=False),flush=True)
    r.write('transfer',rows)
    r.write('training',profile)
    r.write('angles',angular)


if __name__=='__main__':
    run()
