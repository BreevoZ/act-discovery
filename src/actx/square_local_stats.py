"""Z25e. Direct label slopes, changing normalization and covariance of fitted scales."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import square_local as d
from .inference import holm,group_sum
from .compact import write_csv

a=d.a
FIELDS=d.c.FIELDS
IDX=d.c.INDICES
MODELS=['proj_D','proj_X','direct_D','direct_X','smooth_D','smooth_X']
REF=['proj_D','proj_X','proj_D','proj_X','proj_D','proj_X','direct_D','direct_X','proj_D','proj_X',
     'direct_D','direct_X','proj_D','proj_X','direct_D','direct_X','four_P','four_Q']


def standard(n,p,y):
    """Effect for one global RMS of the residualized predictor and its regional influence."""
    N=n.sum()
    T=p.sum()
    S=y.sum(axis=0)
    if min(n.min(),p.min())<=0. or n.max()>=N or p.max()>=T:
        raise ValueError('normalization')
    b=S/np.sqrt(T*N)
    v=y/np.sqrt(T*N)-.5*(p/T+n/N)[:,None]*b
    leave=(S-y)/np.sqrt((T-p)*(N-n))[:,None]
    np.testing.assert_allclose(v.sum(axis=0),0.,atol=1.e-10)
    return b,v,leave


def error(u,group):
    v=group_sum(u,group)
    return np.linalg.norm(v,axis=0)*np.sqrt(len(v)/(len(v)-1.))


def contrasts(block,n,p,y,scale=None):
    if scale is None:
        scale=np.ones(len(n))
    power=p*scale**2
    raw=y*scale[:,None]
    b,u,loo=a.scalar(power,raw)
    s,v,sloo=standard(n,power,raw)
    np.testing.assert_allclose(b*np.sqrt(power.sum()/n.sum()),s,atol=1.e-9)
    if not len(block)==len(n):
        raise ValueError('group length')
    return b,u,loo,s,v,sloo,power,raw


def summary(z,tag,j):
    gram=z['gram'][:,j]
    quality=z['quality'][:,j]
    n=z['n'][:,j]
    block=z['block']
    case=d.CASES[j]
    fits=[contrasts(block,n,gram[:,i,i],z['score'][:,j,i]) for i in range(len(d.NAMES))]
    core={'survey':tag,'case':case}
    reports=[]
    geometry=[]
    other=[]
    for i,key in enumerate(d.NAMES):
        h=d.NAMES.index(REF[i])
        y,u,loo,s,v,sloo,p,raw=fits[i]
        y0,u0,loo0,s0,v0,sloo0,p0,raw0=fits[h]
        r=gram[:,i,h].sum()/np.sqrt(p.sum()*p0.sum())
        if abs(r)>1.+1.e-9:
            raise ArithmeticError('correlation')
        cond=quality[:,i,2]
        geom=dict(model=key,n=n.sum(),regions=len(block),rank=z['rank'][:,j].sum(),
                 mean_extra=quality[:,i,0].mean(),alias=(quality[:,i,0]<quality[:,i,1]).sum(),
                 condition=cond.max(),peak=p.max()/p.sum(),min_area=p.min(),rms=np.sqrt(p.sum()/n.sum()),
                 retained=p.sum()/quality[:,i,4].sum(),relative=p.sum()/p0.sum(),
                 reference=REF[i],correlation=r)
        geometry.append(dict(**core,**geom))
        main=key in ('smooth_D','smooth_X') and j<2
        signs=a.sign_p(raw[:,IDX]) if main else np.full(len(IDX),np.nan)
        for w,off in a.GEO if main else [a.GEO[0],(18.,0.)]:
            group=a.merge_blocks(block,w,off)
            num=len(np.unique(group))
            se=error(u,group)
            ss=error(v,group)
            paired=error(v-v0,group)
            if se.min()<=0. or ss.min()<=0. or not np.isfinite(se+ss).all():
                raise ArithmeticError('invalid area influence')
            pval=2.*student.sf(abs(y/se),num-1)
            indices=range(len(a.OBS)) if w==6 else IDX
            for b in indices:
                f,radius=a.OBS[b]
                reports.append(dict(**core,model=key,width=w,offset=off,groups=num,field=f,radius=radius,
                          value=y[b],se=se[b],p=pval[b],std=s[b],std_se=ss[b],
                          low=loo[:,b].min(),high=loo[:,b].max(),reference=REF[i],
                          contrast=s[b]-s0[b],paired_se=paired[b],
                          sign=signs[IDX.index(b)] if b in IDX and w==6 else np.nan))
        if key not in MODELS or j>1:
            continue
        for kind,scale in [('rms',z['rms']),('rms2',z['rms']**2),('unit',np.sqrt(n/p))]:
            b1,u1,loo1,t,a1,L,p1,_=contrasts(block,n,p,raw,scale)
            e=error(a1,block)
            delta=error(a1-v,block)
            if kind=='unit':
                np.testing.assert_allclose(p1,n,rtol=1.e-10)
            for k,(field,radius) in enumerate(a.OBS):
                other.append(dict(**core,model=key,scale=kind,field=field,radius=radius,
                            n=n.sum(),groups=len(block),peak=p1.max()/p1.sum(),
                            standard=t[k],se=e[k],min_loo=L[:,k].min(),max_loo=L[:,k].max(),
                            original=s[k],change=t[k]-s[k],change_se=delta[k]))
    return reports,geometry,other


def run():
    rows=[]
    info=[]
    scales=[]
    for tag in d.m.o.SAMPLES:
        z=d.collect(tag)
        for j in range(len(d.CASES)):
            v,w,t=summary(z,tag,j)
            rows.extend(v)
            info.extend(w)
            scales.extend(t)
    u=pd.DataFrame(rows)
    use=(u.model.isin(['smooth_D','smooth_X'])&u.field.isin(['y4','cib4'])&
         u.radius.isin([1.5,2.1])&u['case'].isin(['main','outside20']))
    key=['case','width','offset']
    groups=u[use].groupby(key)
    if (groups.size()!=24).any() or len(groups)!=2*len(a.GEO):
        raise ValueError('family size')
    u.loc[use,'adj']=groups.p.transform(holm)
    native=use&(u.width==6)
    u.loc[native,'sign_holm']=u[native].groupby(key).sign.transform(holm)
    print(u[native&(u.field=='y4')][['survey','case','model','radius','value','se','std','std_se',
           'p','adj','sign_holm']].round(6).to_string(index=False))
    for key,frame in [('fits',u),('geometry',pd.DataFrame(info)),('scales',pd.DataFrame(scales))]:
        write_csv(a.OUT/f'square_local_{key}.csv',frame)


if __name__=='__main__':
    run()
