"""Z73b. Profile tilts of the pre-mask radio flux distribution by ACT clearance."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_dilation_offsets as h,flux_tilt as q

s,d,r,m=h.s,h.d,h.r,h.m
CASES=['main','low','high','shift','half0','half1','all','abs','stable','six','ten',
       'both','I','off12','off24','global','cubic','quartic','curve','control_Y']
FLUX=[10.,15.,20.,30.,40.,50.,70.,100.,150.,200.,300.,500.]
PIVOT=50.
BASE=15.


@dataclass
class Sample:
    cells: np.ndarray
    x: np.ndarray
    index: np.ndarray
    flux: np.ndarray
    response: np.ndarray


def inputs(area):
    u=m.collect(area)
    src=d.b.collect(area)
    v=d.collect(area)
    return v,{k:r.collect(u,src,j=k) for k in range(2)}


def data(v,samples,case):
    grid=int(case=='shift')
    sample=samples[grid]
    cells=sample.cells[sample.support()]
    limits={'low':(10.,200.),'high':(20.,500.)}.get(case,(10.,500.))
    flux=v['flux']
    sky=v['cells'][grid]
    mode=case if case in r.SOURCES else 'Y' if case=='control_Y' else 'T'
    rms=r.amplitude(sample.sky[sample.support()],mode)
    wanted=np.isin(sky,cells)&(flux>=limits[0])&(flux<limits[1])
    if case=='stable':
        wanted&=v['stable']==1
    name={'six':'S1','ten':'S2','I':'I0','both':'both0'}.get(case,'S0')
    ix=h.LAYERS.index(name)
    if case in ['off12','off24']:
        eligible,ref=h.offsets(v,int(case=='off24'))
        wanted&=eligible
        selected=ref[:,ix]
    else:
        selected=h.flags(v['center'])[:,ix]
    k,index=np.unique(sky[wanted],return_inverse=True)
    a=np.searchsorted(cells,k)
    np.testing.assert_equal(k,cells[a])
    reference=BASE if mode not in ['Y'] else np.median(rms)
    return Sample(k,np.log(rms[a]/reference),index,flux[wanted],selected[wanted])


def design(sample,case):
    """Base rows, curvature and interaction. Higher powers are diagnostic."""
    levels=sample.cells//1000
    if case=='global':
        levels=np.zeros_like(levels)
    labels,row=np.unique(levels,return_inverse=True)
    rows=np.eye(len(labels))[row]
    side=[f'row{k}' for k in labels]
    degree={'cubic':3,'quartic':4,'curve':4}.get(case,2)
    names=[*side,'k','b']
    if degree>=3:
        names.append('u3')
    if degree>=4:
        names.append('u4')
    if case=='curve':
        names+=['xu2','xu3','x2u']
    g=np.zeros((len(row),degree,len(names)))
    g[:,0,:len(side)]=rows
    g[:,1,len(side)]=-.5
    g[:,0,len(side)+1]=sample.x
    for i in range(3,degree+1):
        g[:,i-1,names.index(f'u{i}')]=1.
    if case=='curve':
        g[:,1,-3]=sample.x
        g[:,2,-2]=sample.x
        g[:,0,-1]=sample.x**2
    return names,g


def problem(sample,case,order=24):
    names,g=design(sample,case)
    t=q.Profile(sample.cells[sample.index],np.log(sample.flux/PIVOT),sample.response,g,order)
    np.testing.assert_array_equal(sample.cells,t.keys)
    return names,t


def bounds(coef,cov,n,alpha=.025):
    b,k=coef
    z=t.isf(alpha/2.,n-1)
    intervals=q.fieller(b,k,cov,z)
    return intervals,z


def pieces(pools):
    a=q.combine(pools)
    def label(x):
        if np.isneginf(x):
            return '-inf'
        if np.isposinf(x):
            return 'inf'
        return f'{x:.10g}'
    return dict(pieces=len(a),limits=' | '.join(label(lo)+' to '+label(hi) for lo,hi in a),
                zero=int(any(l<=0.<=u for l,u in a)),one=int(any(l<=1.<=u for l,u in a)))


def evaluate(area,case,sample,out):
    names,model=problem(sample,case)
    index=np.array([names.index('b'),names.index('k')])
    coef,pred,it=model.fit()
    b,k=theta=coef[index]
    direct,grad,expect=model.direct(coef)
    err=np.max(abs(direct-pred.scores))
    gap=np.max(abs(grad-pred.gradient))
    if err>1.e-7 or gap>1.e-5:
        raise ArithmeticError(('ungrouped score',area,case,err,gap))
    meta=dict(area=area,case=case,n=len(sample.index),cells=len(model.n),passes=model.k.sum())
    out['numerics'].append(dict(**meta,iterations=it,score=pred.scores.sum(),score_error=err,
              gradient_error=gap,condition=np.linalg.cond(pred.info),maximum=expect.max(),
              exceeds=(expect>1.+1.e-10).sum()))
    if case in ['main','cubic','quartic','curve','off12','off24']:
        for lo,hi in zip(FLUX[:-1],FLUX[1:],strict=True):
            mask=(sample.flux>=lo)&(sample.flux<hi)
            raw=sample.response[mask]
            expected=expect[mask]
            out['bins'].append(dict(**meta,low=lo,high=hi,count=mask.sum(),
                    observed=raw.mean(),predicted=expected.mean(),difference=(raw-expected).mean(),
                    exceeds=(expected>1.+1.e-10).sum()))
    grids=s.GRID if case=='main' else s.GRID[:1]
    pool=[]
    for scale in grids:
        blocks=model.keys if scale==(6,0) else s.p.group(model.keys,scale)
        keys=np.unique(blocks)
        deleted=[]
        for key in keys:
            active=blocks!=key
            fit,_,_=model.fit(active,coef)
            deleted.append(fit)
        fits=np.stack(deleted)
        n=len(keys)
        centered=fits[:,index]-fits[:,index].mean(axis=0)
        cov=(n-1.)/n*centered.T@centered
        intervals,z=bounds(theta,cov,n)
        eb,ek=np.sqrt(cov.diagonal())
        eb1=np.sqrt(cov[0,0]+cov[1,1]-2*cov[0,1])
        pool.extend(intervals)
        row=dict(**meta,width=scale[0],offset=scale[1],blocks=n,b=b,b_se=eb,k=k,k_se=ek,
                cov=cov[0,1],beta=b/k,lower_b=b-z*eb,upper_b=b+z*eb,lower_k=k-z*ek,
                upper_k=k+z*ek,b_minus_k=b-k,diff_se=eb1,lower_diff=b-k-z*eb1,upper_diff=b-k+z*eb1)
        out['grid'].append(dict(**row,**pieces(intervals)))
        if scale==(6,0):
            base=row
            diff=np.max(abs(fits[:,index]-theta),axis=0)
            for j,name in enumerate(names):
                supported=(model.design[:,:,j]!=0.).any(axis=1)
                valid=np.array([np.any(supported&(blocks!=key)) for key in keys])
                out['coef'].append(dict(area=area,case=case,name=name,value=coef[j],
                         se=np.std(fits[:,j])*np.sqrt(n-1.) if valid.all() else np.nan,
                         missing=(~valid).sum()))
        if case=='main':
            out['delete'].extend(dict(area=area,width=scale[0],offset=scale[1],region=key,
                             b=c[0],k=c[1]) for key,c in zip(keys,fits[:,index],strict=True))
    out['summary'].append(dict(**base,max_db=diff[0],max_dk=diff[1],**pieces(pool)))
    print(area,case,len(model.keys),b,k,b/k,pieces(pool)['limits'],flush=True)


def run():
    out={name:[] for name in ['summary','grid','coef','delete','numerics','bins']}
    for area in m.u.AREAS:
        v,g=inputs(area)
        for case in CASES:
            a=data(v,g,case)
            evaluate(area,case,a,out)
    print(pd.DataFrame(out['summary']).query('case=="main"').to_string(index=False),flush=True)
    for key,rows in out.items():
        d.write(key,rows)


if __name__=='__main__':
    run()
