"""Z110. ACT associations with radio orientation repeatability inside resolution classes."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_repeat_center as c,racs_repeat_axes as r,racs_resolution_cells as m

a=c.a
AREAS=['act','north','south','spt','at20']
BANDS=['flat','steep']
FOCAL=['same','local']


def cells(w,case='main'):
    """Precompute cell IDs. On deletion the cells have fixed boundaries and changing means."""
    f=w.F.values
    alpha=w.Am.values
    if case=='first':
        f=w.flux.values
        alpha=w.Am1.values
    if case=='second':
        f=w.p_flux.values
        alpha=w.Am2.values
    code=m.labels(w,f,alpha,case)
    controls={'low2':np.floor((w.p_wide.values-1.)/.04),
           'mid':np.floor((w.mid_wide.values-1.)/.04),
           'axis1':np.floor(w.amp1.values/.02),'axis2':np.floor(w.amp2.values/.04),
           'psf':np.floor(np.log(w.p_beam1.values/w.p_beam2.values)/.05),
           'noise':np.floor(np.log(w.p_noise.values/.15)/.25)}
    keys=[code,w.dec.values< -40.]
    if case in controls:
        keys.append(controls[case])
    return np.unique(np.column_stack(keys),axis=0,return_inverse=True)[1]


def sky(w,area):
    if area=='act':
        return (w.north|w.south).values,w.act_site_on.values
    if area in ['north','south']:
        return w[area].values,w.act_site_on.values
    if area=='spt':
        return w.spt.values,w.spt_sync_on.values
    if area=='at20':
        return np.ones(len(w),bool),w.at20.values
    raise ValueError('area')


@dataclass
class Sample:
    index: np.ndarray
    label: np.ndarray
    cell: np.ndarray
    meta: dict

    def fit(self,keep,values,support=None):
        valid=keep[self.index]
        z=self.label[valid]
        cnt=self.cell[valid]
        i=self.index[valid]
        x=values[i]
        weight,mass,number=m.coarsened(cnt,z)
        value=weight@x
        if support is not None:
            check=np.zeros(x.shape[1])
            for flag in [0,1]:
                ok=z==flag
                sign=2*flag-1
                p=weight[ok]*sign
                np.testing.assert_allclose(p.sum(),1.,atol=1.e-10)
                if p.min() < -1.e-14:
                    raise ArithmeticError('invalid weights')
                mean=p@x[ok]
                check+=sign*mean
                support.append(dict(**self.meta,hit=flag,total=(self.label==flag).sum(),
                        supported=ok.sum(),used=(p>0.).sum(),effective=1./(p@p),max_weight=p.max(),
                        mass=mass,cells=number,**dict(zip(c.NAMES,mean,strict=True))))
            np.testing.assert_allclose(check,value,atol=1.e-10)
        return value


def sample(w,area,band,flag,code,case='main',eligible=None):
    allowed,label=sky(w,area)
    mask=allowed&(w.resolved.values==flag)&((w.Am.values>=-.5)==(band=='flat'))
    if eligible is not None:
        mask&=eligible
    index=np.flatnonzero(mask)
    if band not in BANDS or not np.isin(label[index],[0.,1.]).all():
        raise ValueError('labels')
    return Sample(index,label[index].astype(float),code[index],dict(area=area,band=band,
                  flag=flag,case=case))


def update(values,x,y,fit):
    """Only columns depending on the reference set change on a block deletion."""
    _,_,local,shared,pooled,m1,m2=fit
    for key,arr in [('local',local.real),('reference',values[:,0]-local.real),
                    ('shared',shared.real),('pooled',pooled.real),('turn_local',local.imag),
                    ('ref1',(x.conj()*m1).real),('ref2',(y.conj()*m2).real)]:
        values[:,c.NAMES.index(key)]=arr


def infer(w,designs,model,full,fit,arr):
    x,y=c.inputs(w)
    support=[]
    grids=[]
    deletes=[]
    point=np.stack([d.fit(fit[0],arr,support) for d in designs])
    vals=arr.copy()
    estimates=[]
    for axis,width,phase,labels in r.blocks(w):
        loc=dict(axis=axis,width=width,phase=phase)
        trials=[]
        for group,keep,partial in model.removals(labels,full):
            scores=c.score(x,y,partial)
            update(vals,x,y,scores)
            use=keep&scores[0]
            v=np.stack([d.fit(use,vals) for d in designs])
            trials.append(v)
            for j,d in enumerate(designs):
                if d.meta['area']=='act' and d.meta['flag']==1 and d.meta['band']=='flat':
                    deletes.append(dict(**loc,**d.meta,group=group,lost=(~keep).sum(),
                        unsupported=(keep&~scores[0]).sum(),**dict(zip(c.NAMES[:7],v[j,:7],strict=True))))
        h=np.stack(trials)
        df=len(h)-1
        err=h.std(axis=0)*np.sqrt(df)
        half=t.isf(.0125,df)*err
        low=point-half
        high=point+half
        estimates.append([err,low,high,h.min(axis=0),h.max(axis=0)])
        for j,d in enumerate(designs):
            for k,key in enumerate(c.NAMES):
                if key in FOCAL or (d.meta['area']=='act' and d.meta['flag']==1 and d.meta['band']=='flat'):
                    grids.append(dict(**d.meta,**loc,blocks=len(trials),term=key,value=point[j,k],
                           se=err[j,k],low=low[j,k],high=high[j,k]))
        print(axis,width,phase,len(h),np.round(err[0,:2],5),flush=True)
    tests=[]
    for j,d in enumerate(designs):
        for k,key in enumerate(c.NAMES):
            record=np.array(estimates)[:,:,j,k]
            primary=(d.meta==dict(area='act',band='flat',flag=1,case='main') and key in FOCAL)
            tests.append(dict(**d.meta,term=key,primary=int(primary),value=point[j,k],
                  low=record[:,1].min(),high=record[:,2].max(),se=record[:,0].max(),
                  min_delete=record[:,3].min(),max_delete=record[:,4].max()))
    return dict(support=support,main=tests,grid=grids,delete=deletes)


def run():
    w=a.collect()
    data=c.prepare(w)
    code=cells(w)
    designs=[sample(w,area,band,flag,code) for area in AREAS for band in BANDS for flag in [1,0]]
    out=infer(w,designs,*data)
    tab=pd.DataFrame(out['main'])
    if tab.primary.sum()!=2:
        raise ArithmeticError('primary count')
    for key,rows in out.items():
        c.write(key,rows)
    print(tab[(tab.primary==1)|((tab.flag==1)&(tab.term=='local'))][[
          'area','band','term','primary','value','low','high']].round(5).to_string(index=False))


if __name__=='__main__':
    run()
