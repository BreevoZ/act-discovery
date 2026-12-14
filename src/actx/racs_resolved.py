"""Z98. Does resolving radio structure predict ACT selection or conditional y?"""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_resolved_data as d,racs_survivor_spectrum as m
from .scatter_regression import grouped

b=d.base
CASES=['main','ref24','four','clear6','clear10','no_cluster','bright','faint','S','M','nv_compact',
       'isolated','tight','clean','field','fine','orientation','first','second','raw','size','axis','snr',
       'common','spectral','simple_color','old_only']
STEPS=['unadjusted','bins','flux','epoch','morph','prior','full']
PRIMARY={'mask':'site','survivor':'y4'}


def locations(w,z,case):
    x=case if case in ['ref24','four','clear6','clear10'] else 'main'
    keep,valid=b.positions(z['flags'],x)
    cols=np.r_[0,5:9] if case=='ref24' else np.arange(5)
    return keep,valid,cols


def restrict(w,z,case):
    keep=np.ones(len(w),bool)
    if case not in CASES:
        raise ValueError('case')
    if case in ['bright','faint']:
        keep&=(w.F.values>=40.) if case=='bright' else (w.F.values<40.)
    if case in ['S','M']:
        keep&=w.code.values==d.u.b.GROUPS.index(case)
    if case in ['isolated','clean']:
        keep&=(w.near.values>180.)&(w.p_near.values>180.)&(w.n_near.values>180.)
    if case in ['no_cluster','clean']:
        keep&=(z['cluster']>10.)&(z['xray']>10.)
    if case in ['tight','clean']:
        keep&=(w.sep.values<=3.)&(w.n_sep.values<=5.)
    if case=='nv_compact':
        keep&=w.n_compact.values==1.
    if case=='old_only':
        keep&=w.s10.values
    return keep


def sample(w,z,target,case):
    use=restrict(w,z,case)
    if target=='mask':
        y={key:w[key].values*100. for key in ['site','site_on','site_off','reject','remaining','inpaint',
                             'raw_center','required','coord2','match20','match60']}
        return w[use],np.column_stack(list(y.values()))[use],list(y)
    if target!='survivor':
        raise ValueError('response')
    keep,valid,cols=locations(w,z,case)
    use&=keep
    v=b.matched(z['field'][use][:,cols],valid[use])
    y={'y4':v[:,2,0,1],'y4_on':v[:,0,0,1],'y4_off':v[:,1,0,1]}
    for j,layer in enumerate(b.MAPS):
        for i,r in enumerate(b.RADII):
            if j==0 and i==1:
                continue
            y[layer+('_'+str(r) if i!=1 else '')]=v[:,2,j,i]
    return w[use],np.column_stack(list(y.values())),list(y)


def predictors(a,case):
    _,cell=b.design(a,'north',case if case in ['fine','field'] else 'main')
    g=np.log(a.F.values/80.)
    u=np.clip(a.lr.values if case=='raw' else a.D.values,-b.CAP,b.CAP)/.1
    q={'first':'A1','second':'A2','old_only':'B'}.get(case,'A')
    color=a[q].values
    x=np.clip(color,-1.8,.9)+.7
    if case=='spectral':
        color_bin=np.searchsorted([-1.2,-.9,-.7,-.5,-.2],color,side='right')
        cell=cell*6+color_bin
    columns=[a.resolved.values.astype(float),g,g*g,abs(u),u,(a.wide.values-1.)/.06,
             a.sep.values/2.,(a.noise.values-.3)/.15,(a.p_noise.values-.3)/.15,a.p_radius.values/2.]
    if case!='nv_compact':
        columns.append(a.n_compact.values)
    morph=len(columns)
    columns.extend([color] if case=='simple_color' else [x,x*x,np.maximum(x-.2,0.)])
    prior=len(columns)
    if case!='field':
        columns.extend([(a.p_beam1.values-15.)/5.,(a.p_beam2.values-12.)/5.])
    if case=='orientation':
        columns.extend([a.pa_cos.values,a.pa_sin.values])
    if case=='snr':
        sn=np.log(a.snr.values/100.)
        columns.extend([sn,sn**2])
    if case=='size':
        r=np.log(a.p_wide.values)/.10
        columns.extend([r,r*r])
    if case=='axis':
        columns.append(a.norm_axis.values)
    z=np.column_stack(columns)
    stop=dict(unadjusted=1,bins=1,flux=3,epoch=5,morph=morph,prior=prior,full=z.shape[1])
    return z,cell,stop


def mixed(f,cell):
    _,i,n=np.unique(cell,return_counts=True,return_inverse=True)
    count=np.bincount(i,f)
    return ((count>0.)&(count<n))[i]


def explicit(x,cell,y):
    _,i,n=np.unique(cell,return_inverse=True,return_counts=True)
    z=x-grouped(x,i,len(n))[i]/n[i,None]
    w=z[:,0]-z[:,1:]@np.linalg.lstsq(z[:,1:],z[:,0],rcond=None)[0]
    w/=w@z[:,0]
    np.testing.assert_allclose(w@x,np.eye(len(x.T))[0],atol=1.e-8)
    np.testing.assert_allclose(grouped(w,i,len(n)),0.,atol=1.e-10)
    return w,w@y


def diagnostic(out,x,cell,y,w,info):
    weight,estimate=explicit(x,cell,y)
    f=x[:,0]
    band=mixed(f,cell)
    for flag in [0,1]:
        mask=f==flag
        u=weight[mask]*(1. if flag else -1.)
        np.testing.assert_allclose(u.sum(),1.,atol=2.e-10)
        a=w[mask]
        row=dict(**info,flag=flag,count=len(a),shared=band[mask].sum(),
               mixed_weight=u[band[mask]].sum(),negative=-u[u<0.].sum(),max_abs=abs(u).max(),
               effective=1./(u@u),mean=y[mask,0].mean(),adjusted=u@y[mask,0])
        for col in ['F','A','n_flux','wide','p_wide','p_axis','snr','p_radius','p_beam1','p_beam2','D']:
            row[col]=u@a[col].values
        out['support'].append(row)
    return estimate


def estimate(out,w,z,target,case):
    sub,y,names=sample(w,z,target,case)
    x,cell,stop=predictors(sub,case)
    if case=='common':
        ok=mixed(x[:,0],cell)
        sub,x,y,cell=sub[ok],x[ok],y[ok],cell[ok]
    meta=dict(target=target,case=case,n=len(sub),cells=len(np.unique(cell)))
    ra=sub.ra.values
    steps=STEPS if case=='main' else ['full']
    grid=[]
    for width,offset in b.s.GRID:
        region=b.s.s.region(ra,width,offset)
        h=m.moments(x,y,cell,region)
        n=len(h.groups)
        critical=t.isf(.0125,n-1)
        slopes={}
        for step in steps:
            nc=stop[step]
            labels=cell if step!='unadjusted' else np.zeros_like(cell)
            data=h if step!='unadjusted' else m.moments(x[:,:1],y,labels,region)
            coef=data.solve(list(range(nc)))[:,0]
            slopes[step]=coef
            info=dict(**meta,step=step)
            if (width,offset)==b.s.GRID[0]:
                direct=diagnostic(out,x[:,:nc],labels,y,sub,info)
                np.testing.assert_allclose(coef[0],direct,atol=1.e-8,rtol=1.e-8)
            np.testing.assert_allclose(coef[:,0],coef[:,1]-coef[:,2],atol=1.e-8)
        if case=='main':
            for lo,hi in zip(STEPS[:-1],STEPS[1:],strict=True):
                slopes['add_'+hi]=slopes[hi]-slopes[lo]
            slopes['joint']=slopes['full']-slopes['unadjusted']
        for step,coef in slopes.items():
            se=coef[1:].std(axis=0)*np.sqrt(n-1.)
            for j,name in enumerate(names):
                if j>0 and (step!='full' or case!='main'):
                    continue
                v=coef[:,j]
                label=dict(**meta,step=step,outcome=name,width=width,offset=offset,regions=n)
                hit=int(case=='main' and step=='full' and name==PRIMARY[target])
                grid.append(dict(**label,primary=hit,value=v[0],se=se[j],
                         low=v[0]-critical*se[j],high=v[0]+critical*se[j],
                         min_delete=v[1:].min(),max_delete=v[1:].max()))
                if hit:
                    out['delete'].extend(dict(**label,region=r,value=val) for r,val in
                                          zip(h.groups,v[1:],strict=True))
    out['grid'].extend(r0 for r0 in grid if case=='main')
    for (step,name),table in pd.DataFrame(grid).groupby(['step','outcome'],sort=False):
        row=table.iloc[0]
        out['main'].append(dict(**meta,step=step,outcome=name,primary=row.primary,
                 value=row.value,se=row.se,max_se=table.se.max(),minimum=table.regions.min(),
                 low=table.low.min(),high=table.high.max(),
                 min_delete=table.min_delete.min(),max_delete=table.max_delete.max()))


def run():
    w,z,_,_=d.collect()
    out={k:[] for k in ['main','support','delete','grid']}
    for target in PRIMARY:
        for case in CASES:
            if target=='mask' and case in ['ref24','four','clear6','clear10']:
                continue
            estimate(out,w,z,target,case)
            print(target,case,flush=True)
    for key,rows in out.items():
        d.write(key,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
