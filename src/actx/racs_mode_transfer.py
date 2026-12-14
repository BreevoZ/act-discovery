"""Z97. Project a nominal point profile out of native ACT disk contrasts."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_modes_fit as m,geometry as g
from .scatter_regression import grouped

d,k,b,p=m.d,m.k,m.b,m.p
W=[1.6,1.4,1.5,1.7,1.8,2.,2.4,3.,4.]
TRIALS=[(w,0.,0.) for w in W]+[(1.6,off,phi) for off in [.10,.30] for phi in [0.,90.]]
CASES=['main','ref24','no_cluster','bright','faint','compact','small']
ENDPOINTS=['observed','predicted','residual']
RADII=b.RADII


def align(a,z):
    parent,archive=b.d.collect()
    loc=parent.set_index('r1').index.get_indexer(a.r1)
    if np.any(loc<0):
        raise ValueError('missing anchor')
    for col in ['r1','r2','ra','dec']:
        np.testing.assert_array_equal(parent[col].values[loc],a[col].values)
    np.testing.assert_array_equal(b.d.d.clear(archive['flags'][loc],2),z['valid'])
    return archive['field'][loc,:,:3].astype(float)


def profiles(ra,dec,mode,trials):
    """Inject each trial on the full CAR cap. No map values enter these gains."""
    i,u,v,x,area=k.layout(ra,dec)
    r=k.radius(x)
    central=r<=b.d.d.d.EDGE[-1]
    rbin=np.searchsorted(b.d.d.d.EDGE,r[central])
    mid=k.pixel_weights(x,area,i,len(ra),dict(mid=mode))[:,0]
    windows=[]
    aperture=[]
    for width,delta,angle in trials:
        if delta:
            a,h=g.destination(ra,dec,delta,np.deg2rad(angle))
            theta=abs(g.vector(a[i],h[i],((21600.-u)/120.)%360.,(v-7559.5)/120.))
        else:
            theta=r
        beam=k.profile(theta,width)
        windows.append(np.bincount(i,mid*beam))
        aperture.append(beam[central])
    gains=np.column_stack(windows)
    value=b.d.d.d.measure(len(ra),i[central],rbin,area[central],aperture)
    cap=value[...,0]-value[...,1]
    if not np.all(np.isfinite(gains)) or np.min(gains)<1.e-4 or np.any(cap<0.):
        raise ValueError('invalid response')
    return cap,gains


def integrals(radius,width):
    """Flat-sky Gaussian with equal-area ring. Only for diagnostic comparison."""
    u=4.*np.log(2.)*(np.asarray(radius)/width)**2
    return np.expm1(-u)**2/u


def ratios(a,valid):
    ra,dec=d.d.directions(a)
    mode=k.design()['mid']
    r,h=ra[valid],dec[valid]
    cap=np.empty((len(r),len(TRIALS),3))
    gain=np.empty((len(r),len(TRIALS)))
    for first in range(0,len(r),104):
        s=slice(first,first+104)
        cap[s],gain[s]=profiles(r[s],h[s],mode,TRIALS)
        if first%5200==0:
            print('injection',first,len(r),flush=True)
    np.testing.assert_allclose(gain[:,0],1.,atol=1.e-10)
    scale=cap/gain[:,:,None]
    np.testing.assert_allclose(scale*gain[:,:,None],cap,atol=1.e-13)
    rows=[]
    for h,(width,offset,angle) in enumerate(TRIALS):
        for j,radius in enumerate(RADII):
            vals=scale[:,h,j]
            rows.append(dict(trial=h,width=width,offset=offset,angle=angle,radius=radius,
                      n=len(r),ideal=integrals(radius,width) if not offset else np.nan,
                      aperture=cap[:,h,j].mean(),gain=gain[:,h].mean(),gain_min=gain[:,h].min(),
                      gain_max=gain[:,h].max(),ratio=vals.mean(),sd=vals.std(),
                      minimum=vals.min(),maximum=vals.max()))
    out=np.zeros((*valid.shape,len(TRIALS),3))
    out[valid]=scale
    return out,rows


def means(y,region):
    ids,j,n=np.unique(region,return_inverse=True,return_counts=True)
    if len(ids)<3:
        raise ValueError('regions')
    u=y.reshape(len(y),-1)
    sub=grouped(u,j,len(ids))
    r=(u.sum(axis=0)-sub)/(len(y)-n[:,None])
    return np.vstack([u.mean(axis=0),r]).reshape(-1,*y.shape[1:])


def observations(val,amp,scale,valid):
    measured=b.matched(val,valid)
    model=b.matched(amp[:,:,:,None]*scale[:,:,None,:],valid)
    return np.stack([measured,model,measured-model],axis=-1)


def middle(field,ids,cols):
    # Apply source and reference selections before taking the scalar mode index.
    return field[ids][:,cols][:,:,:3,1]


def estimate(out,a,z,field,scale,case,trial,axis):
    sub,_,design,tag=m.target(a,z,case)
    ids=sub.index.values
    cols=np.r_[0,5:9] if case=='ref24' else np.arange(5)
    valid=z['valid'][ids][:,cols[1:]]
    y=observations(field[ids][:,cols],middle(z['field'],ids,cols),
                   scale[ids][:,cols,trial],valid)
    x,cell=design[axis]
    width,offset,angle=TRIALS[trial]
    info=dict(case=case,n=len(sub),pivot=axis,trial=trial,width=width,offset=offset,angle=angle)
    main=case=='main' and trial==0 and axis=='high'
    grid=[]
    for step,phase in b.s.GRID:
        reg=b.s.s.region(sub.ra.values,step,phase)
        c,keys=m.fit(x,cell,y,reg,tag)
        stats={'color':c}
        if axis=='high':
            stats['mean']=means(y,reg)
        n=len(keys)
        critical=t.isf(.05/12.,n-1)
        for metric,coef in stats.items():
            np.testing.assert_allclose(coef[...,0]-coef[...,1],coef[...,2],atol=1.e-8)
            np.testing.assert_allclose(coef[:,0]-coef[:,1],coef[:,2],atol=1.e-8)
            se=coef[1:].std(axis=0)*np.sqrt(n-1.)
            for s,slot in enumerate(m.SLOTS):
                if slot!='pair' and not main:
                    continue
                for j,layer in enumerate(b.MAPS[:3]):
                    for l,r in enumerate(RADII):
                        if not main and l!=1:
                            continue
                        for h,label in enumerate(ENDPOINTS):
                            if not main and label!='residual':
                                continue
                            rec=dict(**info,metric=metric,layer=layer,slot=slot,radius=r,term=label)
                            v=coef[:,s,j,l,h]
                            sigma=se[s,j,l,h]
                            hit=main and label=='residual' and slot=='pair' and l==1
                            g=dict(**rec,step=step,phase=phase,regions=n)
                            grid.append(dict(**g,primary=int(hit),value=v[0],se=sigma,
                                low=v[0]-critical*sigma,high=v[0]+critical*sigma,
                                min_delete=v[1:].min(),max_delete=v[1:].max()))
                            if hit:
                                out['delete'].extend(dict(**g,region=i,value=r0) for i,r0 in
                                                     zip(keys,v[1:],strict=True))
    if main:
        out['grid'].extend(r for r in grid if r['slot']=='pair' and r['radius']==2.1)
    for key,v in pd.DataFrame(grid).groupby(['metric','layer','slot','radius','term'],sort=False):
        metric,layer,slot,r,label=key
        row=v.iloc[0]
        out['main'].append(dict(**info,metric=metric,layer=layer,slot=slot,radius=r,term=label,
             primary=row.primary,value=row.value,se=row.se,max_se=v.se.max(),minimum=v.regions.min(),
             low=v.low.min(),high=v.high.max(),min_delete=v.min_delete.min(),max_delete=v.max_delete.max()))


def run():
    a,z=d.collect()
    field=align(a,z)
    scale,check=ratios(a,z['valid'])
    out=dict(gain=check,main=[],grid=[],delete=[])
    for case in CASES:
        estimate(out,a,z,field,scale,case,0,'high')
    estimate(out,a,z,field,scale,'main',0,'low')
    for trial in range(1,len(TRIALS)):
        estimate(out,a,z,field,scale,'main',trial,'high')
    for key,rows in out.items():
        k.write('transfer_'+key,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
