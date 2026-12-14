"""Z119. Does squared response on real ACT offsets vary with subpixel phase?"""
import numpy as np
import pandas as pd
from . import act_filter as f

a,K,F=f.a,f.K,f.FOLDS
METHODS=['matched','disk']
NAMES=['constant','cy','sy','cy2','sy2','cx','sx','cx2','sx2']
J=NAMES.index('cy2')
D=len(NAMES)
R=2*K+2


def coordinates(data,v,area,case):
    w,t,g,_=data
    grade={'clear6':1,'clear10':2}.get(case,0)
    ok=a.z.d.clear(t['flags'],grade)
    valid=g&ok[:,1:]
    keep=ok[:,0]&(valid[:,:4].sum(axis=1)>=2)&(valid[:,4:].sum(axis=1)>=2)
    keep&=a.sample.sky(w,area)
    np.testing.assert_array_equal(v.ra,w.ra.values[keep])
    ra,dec=a.z.directions(w[keep].reset_index(drop=True))
    return 7559.5+120.*dec[:,1:][v.test],21600.-120.*ra[:,1:][v.test]


def design(y,x):
    cols=[np.ones(len(y))]
    for phase in [y,x]:
        for k in [1,2]:
            angle=2.*np.pi*k*(phase%1.)
            cols.extend([np.cos(angle),np.sin(angle)])
    return np.column_stack(cols)


def vectors(v):
    y=v.x[v.test]
    d=v.d[v.test][:,1:2]
    return np.column_stack([y[:,:K],y[:,:K]*d,y[:,K+1],np.ones(len(y))])


def sufficient(v,x,y):
    """Per-anchor least squares and power moments, including the constant for centering."""
    n=len(v.ra)
    h=v.x[:,:,:K]
    c=h.swapaxes(1,2)@(h*(v.fit/v.fit.sum(axis=1)[:,None])[:,:,None])
    out=np.empty((n,K*K+D*D+D*R*R))
    out[:,:K*K]=c.reshape(n,-1)
    nums=v.test.sum(axis=1)
    offsets=np.r_[0,np.cumsum(nums)]
    for i in range(0,n,384):
        end=min(i+384,n)
        j=slice(offsets[i],offsets[end])
        start=offsets[i:end]-offsets[i]
        def avg(t):
            return np.add.reduceat(t.reshape(len(t),-1),start,axis=0)/nums[i:end,None]
        out[i:end,K*K:K*K+D*D]=avg(x[j,:,None]*x[j,None,:])
        prod=(y[j,:,None]*y[j,None,:]).reshape(len(x[j]),-1)
        out[i:end,K*K+D*D:]=avg(x[j,:,None]*prod[:,None,:])
    return out


def solve(tab,center=False):
    n=len(tab)
    train=tab[:,:,:K*K].reshape(n,F,K,K)
    mat=tab[:,:,K*K:K*K+D*D].reshape(n,F,D,D).sum(axis=1)
    block=tab[:,:,K*K+D*D:].reshape(n,F,D,R,R)
    basis=f.profile(train.sum(axis=1,keepdims=True)-train)[0]
    coeff=np.zeros((n,F,2,R))
    coeff[:,:,0,:2*K]=basis.swapaxes(-1,-2).reshape(n,F,2*K)
    coeff[:,:,1,-2]=1.
    if center:
        numerator=(coeff@block[:,:,0,:,-1:])[...,0]
        coeff[:,:,:,-1]=-numerator/block[:,:,0,-1,-1,None]
    resp=(coeff[:,:,None]@block)*coeff[:,:,None]
    right=resp.sum(axis=(1,4))
    if np.any(right[:,0]<=0):
        raise ArithmeticError('invalid power')
    beta=np.linalg.solve(mat,right)
    power=right[:,0]/mat[:,0,0,None]
    return (beta/power[:,None,:]).swapaxes(1,2),power,coeff


def explicit(v,x,y,co,center):
    j=np.nonzero(v.test)[0]
    w=1./v.test.sum(axis=1)[j]
    fold=v.fold()[j]
    val=(co[fold]@y[:,:,None])[:,:,0]
    if center:
        for g in np.unique(fold):
            i=fold==g
            np.testing.assert_allclose(w[i]@val[i]/w[i].sum(),0.,atol=1.e-8)
    y2=val**2
    avg=w@y2/w.sum()
    root=np.sqrt(w)[:,None]
    beta=np.linalg.lstsq(root*x,root*y2,rcond=None)[0]/avg
    return beta.T,avg,y2,w


def bins(phases,w,m,signal,mu,info):
    rows=[]
    nb=24
    for lab,phase in zip(['row','col'],phases,strict=True):
        u=np.floor(((phase+.5)%1.)*nb).astype(int)
        count=np.bincount(u,minlength=nb)
        mass=np.bincount(u,weights=w,minlength=nb)
        if mass.min()<=0.:
            raise ValueError('empty phase')
        val=np.bincount(u,weights=w*signal,minlength=nb)/mass
        for i in range(nb):
            rows.append(dict(**info,method=m,axis=lab,bin=i,center=(i+.5)/nb-.5,
                          count=count[i],mass=mass[i],power=val[i],relative=val[i]/mu))
    return rows


def analyze(data,area,layer,case):
    v=f.panel(data,area,layer,case)
    phases=coordinates(data,v,area,case)
    x=design(*phases)
    y=vectors(v)
    fold=v.fold()
    tab=sufficient(v,x,y)
    q=f.rowsum(tab,fold,F)
    trials={}
    for width,phase in f.s.GRID:
        reg=f.s.s.region(v.ra,width,phase)
        ids,j=np.unique(reg,return_inverse=True)
        by=f.rowsum(tab,j*F+fold,len(ids)*F).reshape(len(ids),F,-1)
        trials[width,phase]=(ids,by[:, :,K*K].sum(axis=1),q[None]-by)
    out={k:[] for k in ['main','delete','curve']}
    for center in ([False,True] if case=='main' else [False]):
        info=dict(area=area,layer=a.MAPS[layer],case='center' if center else case,
                  n=len(v.ra),sites=len(x))
        point,avg,coef=solve(q[None],center)
        beta,power,signal,w=explicit(v,x,y,coef[0],center)
        np.testing.assert_allclose(avg[0],power,rtol=2.e-9)
        np.testing.assert_allclose(point[0],beta,atol=1.e-9,rtol=2.e-9)
        stats=[]
        for (width,phase),(ids,lost,tr) in trials.items():
            z=solve(tr,center)[0]
            df=len(ids)-1
            span=f.t.isf(.0125,df)*np.sqrt(df)*z.std(axis=0)
            stats.append([span,z.min(axis=0),z.max(axis=0)])
            if case=='main' and not center and layer==3:
                out['delete'].extend(dict(**info,width=width,phase=phase,block=k,lost=n,
                    matched=r[0,J],disk=r[1,J]) for k,n,r in zip(ids,lost,z,strict=True))
        stats=np.array(stats)
        for i,m in enumerate(METHODS):
            if case=='main' and not center:
                out['curve']+=bins(phases,w,m,signal[:,i],power[i],info)
            for j,name in enumerate(NAMES):
                h=stats[:,0,i,j].max()
                out['main'].append(dict(**info,method=m,term=name,value=beta[i,j],
                       low=beta[i,j]-h,high=beta[i,j]+h,power=power[i],coordinate=w@x[:,j]/w.sum(),
                       min_delete=stats[:,1,i,j].min(),max_delete=stats[:,2,i,j].max(),
                       primary=int(case=='main' and not center and layer==3 and i==0 and j==J)))
    return out


def run():
    data=a.collect()
    out=[]
    for case in ['main','reverse','clear6','clear10']:
        for area in f.AREAS:
            for j in (range(len(a.MAPS)) if case=='main' else [3]):
                out.append(analyze(data,area,j,case))
                r=out[-1]['main'][J]
                print(case,area,r['layer'],np.round([r[k] for k in ['value','low','high']],5),flush=True)
    for key in out[0]:
        tab=pd.DataFrame([r for u in out for r in u[key]])
        if key=='main' and tab.primary.sum()!=2:
            raise ValueError('primary count')
        a.write('alias_power_'+key,tab)


if __name__=='__main__':
    run()
