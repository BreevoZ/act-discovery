"""Z119. Real and injected outputs on fixed positions with translated sampling."""
import numpy as np
from . import act_filter_translate as t
from .act_filter_phase import D

f,a=t.f,t.a
K=a.K
M=len(t.PHASE)
N=M+1
R=2*K+1
C=np.cos(2.*np.pi*t.PHASE)
S=np.sin(2.*np.pi*t.PHASE)
C2=np.cos(4.*np.pi*t.PHASE)
ROWS=['phi'+str(j) for j in range(M)]+['native','average','cos','sin','pair']
METHODS=['matched','disk']
TERMS=['power','power_native','power_mean','power_pair','fraction','cos_share','sin_share',
       'cy','cy2','response','response_native','response_cos','response_sin','snr','snr_mean']


def transform():
    # Native output follows the ordered phase samples.
    proj=np.eye(N).tolist()
    proj+=[np.r_[np.ones(M)/M,0.],np.r_[np.sqrt(2.)*C/M,0.],np.r_[np.sqrt(2.)*S/M,0.]]
    proj.append(.5*(np.eye(N)[0]+np.eye(N)[M//2]))
    return np.array(proj)


def augmented(raw,slope,case):
    if case not in ['main','short','fixed']:
        raise ValueError('case')
    d=slope if case!='fixed' else D
    def combine(z):
        return np.concatenate([z[:,:,:K],z[:,:,:K]*np.asarray(d)[...,None],z[:,:,K:]],axis=-1)
    return combine(raw[:,:,:,int(case=='short')]),combine(raw[:,:,:,2])


def sufficient(v,sky,model):
    """Pack mean training products, output second moments and injected means."""
    n=len(v.ra)
    h=v.x[:,:,:K]
    c=h.swapaxes(1,2)@(h*(v.fit/v.fit.sum(axis=1)[:,None])[:,:,None])
    out=np.empty((n,K*K+len(ROWS)*R*R+N*R))
    out[:,:K*K]=c.reshape(n,-1)
    nums=v.test.sum(axis=1)
    offsets=np.r_[0,np.cumsum(nums)]
    proj=transform()
    for i in range(0,n,200):
        end=min(i+200,n)
        j=slice(offsets[i],offsets[end])
        start=offsets[i:end]-offsets[i]
        def avg(x):
            return np.add.reduceat(x.reshape(len(x),-1),start,axis=0)/nums[i:end,None]
        z=proj@sky[j]
        out[i:end,K*K:-N*R]=avg(z[:,:,:,None]*z[:,:,None,:])
        out[i:end,-N*R:]=avg(model[j])
    return out


def solve(q):
    n=len(q)
    train=q[:,:,:K*K].reshape(n,f.FOLDS,K,K)
    basis=f.profile(train.sum(axis=1,keepdims=True)-train)[0]
    weights=np.zeros((n,f.FOLDS,2,R))
    weights[:,:,0,:2*K]=basis.swapaxes(-2,-1).reshape(n,f.FOLDS,2*K)
    weights[:,:,1,-1]=1.
    powers=q[:,:,K*K:-N*R].reshape(n,f.FOLDS,len(ROWS),R,R)
    amp=q[:,:,-N*R:].reshape(n,f.FOLDS,N,R)
    value=((weights[:,:,None]@powers)*weights[:,:,None]).sum(axis=(1,4)).swapaxes(1,2)
    ref=(weights@amp.swapaxes(-1,-2)).sum(axis=1)
    return weights,value,ref


def features(energy,response,count):
    p=energy/count[:,None,None]
    y=response/count[:,None,None]
    z=p[:,:,:M]
    a,b,c,d,e=np.moveaxis(p[:,:,M:],2,0)
    power=z.mean(axis=2)
    amp=y[:,:,:M].mean(axis=2)
    if not np.all(p>=0.) or not np.all(power>=b+c+d-1.e-10):
        raise ArithmeticError('impossible harmonic fraction')
    return np.stack([power,a,b,e,1.-b/power,c/power,d/power,
            2.*(z@C)/M/power,2.*(z@C2)/M/power,
            amp,y[:,:,M],2.*(y[:,:,:M]@C)/M,2.*(y[:,:,:M]@S)/M,
            amp/np.sqrt(power),amp/np.sqrt(b)],axis=-1)


def direct(v,sky,model,weights):
    idx=np.nonzero(v.test)[0]
    count=v.test.sum(axis=1)[idx]
    mat=weights[v.fold()[idx]].swapaxes(1,2)
    y=sky@mat
    g=model@mat
    val=transform()@y
    energy=((val**2)/count[:,None,None]).sum(axis=0).T
    response=(g/count[:,None,None]).sum(axis=0).T
    phase=y[:,:M,:]
    change=(phase-phase.mean(axis=1,keepdims=True))**2
    share=change.mean(axis=1)/count[:,None]
    pct=share.sum(axis=0)/energy[:,:M].mean(axis=1)
    return energy,response,pct


def analyze(trial,area,case):
    v,raw,slope=trial
    sky,model=augmented(raw,slope,case)
    fold=v.fold()
    tab=sufficient(v,sky,model)
    q=f.rowsum(tab,fold,f.FOLDS)
    mat,p,y=solve(q[None])
    count=len(v.ra)
    stats=features(p,y,np.array([count]))[0]
    explicit,amps,share=direct(v,sky,model,mat[0])
    np.testing.assert_allclose(explicit,p[0],rtol=5.e-9,atol=1.e-7)
    np.testing.assert_allclose(amps,y[0],rtol=5.e-10,atol=1.e-8)
    np.testing.assert_allclose(share,stats[:,TERMS.index('fraction')],atol=1.e-9)
    if case=='main':
        check=f.estimate(v)[3]
        np.testing.assert_allclose(p[0,:,M]/count,check[[f.J,1]],rtol=1.e-9)
    grids=[]
    for width,phase in f.s.GRID:
        reg=f.s.s.region(v.ra,width,phase)
        ids,j,n=np.unique(reg,return_inverse=True,return_counts=True)
        by=f.rowsum(tab,j*f.FOLDS+fold,len(ids)*f.FOLDS).reshape(len(ids),f.FOLDS,-1)
        _,energy,resp=solve(q[None]-by)
        vals=features(energy,resp,count-n)
        df=len(ids)-1
        span=f.t.isf(.0125,df)*np.sqrt(df)*vals.std(axis=0)
        grids.append([span,vals.min(axis=0),vals.max(axis=0)])
    summ=np.array(grids)
    out=[]
    curve=[]
    for k,name in enumerate(METHODS):
        info=dict(area=area,case=case,method=name,n=count,sites=len(sky))
        for j,key in enumerate(TERMS):
            x=stats[k,j]
            h=summ[:,0,k,j].max()
            out.append(dict(**info,term=key,value=x,low=x-h,high=x+h,
                 min_delete=summ[:,1,k,j].min(),max_delete=summ[:,2,k,j].max()))
        for j,phi in enumerate(t.PHASE):
            curve.append(dict(**info,phase=phi,power=p[0,k,j]/count,response=y[0,k,j]/count,
                          relative=p[0,k,j]/p[0,k,:M].mean()))
    print(area,case,stats[:,[0,2,4,5,8,9]].round(6),flush=True)
    return out,curve


def run():
    trials,_=t.collect()
    rows=[]
    points=[]
    for area,trial in zip(f.AREAS,trials,strict=True):
        for case in ['main','short','fixed']:
            u,v=analyze(trial,area,case)
            rows+=u
            points+=v
    a.write('translate_main',rows)
    a.write('translate_curve',points)


if __name__=='__main__':
    run()
