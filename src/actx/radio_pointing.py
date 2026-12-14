"""Z77c. A direct test of the original design grid, distinct from final images."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree
from scipy.stats import t
from . import radio_mosaic_sample as m
from .compact import write_csv

s,g,q=m.s,m.g,m.q
# Bock, Large & Sadler (1999), Table 2, fields 1082 through 2713.
# Declinations in absolute degrees, minutes, seconds. 96 pointings per row.
DMS=[(51,41,24),(49,53,24),(48,13,12),(46,42,36),(45,24,24),(44,6,36),
     (42,48,36),(41,30,36),(40,13,12),(38,55,48),(37,38,24),(36,21,0),
     (35,4,12),(33,48,0),(32,31,12),(31,15,36),(29,59,24)]
PERIOD=360./96.
KEYS={'overlap':['alpha','same'],'extension':['same','noise']}
CASES=['main','compact','bright','alternate','local','fine','core']
TRANSFORM=['sphere','projected']


def write(name,records):
    write_csv(g.o.ROOT/'results'/('radio_pointing_'+name+'.csv'),pd.DataFrame(records))


def grid():
    dec=-np.array(DMS)@np.array([1.,1./60.,1./3600.])
    origin=((np.arange(len(dec))+1)%2)*.5
    ra=(origin[:,None]+np.arange(96))*PERIOD
    return ra.ravel(),np.repeat(dec,96)


def position(r,d,kind):
    if kind not in TRANSFORM:
        raise ValueError('distance metric')
    v=g.o.rb.xyz(r,d)
    return v if kind=='sphere' else v[:,:2]


def distance(ra,dec,kind,phase=0.):
    if np.any((dec< -48.1)|(dec> -29.9)):
        raise ValueError('observing grid')
    u,v=grid()
    tree=cKDTree(position(u,v,kind))
    x,index=tree.query(position((ra-phase*PERIOD)%360.,dec,kind))
    if kind=='sphere':
        return g.d.arcsec(x)/3600.,index
    return np.rad2deg(x),index


def check(ra,dec,kind,x):
    """Direct comparison against every pointing for a fixed subset."""
    indices=np.unique(np.r_[np.arange(0,len(x),max(len(x)//64,1)),np.argsort(-x)[:8],
                           np.argsort(np.minimum(ra,360.-ra))[:8]])
    u,v=grid()
    if kind=='sphere':
        sources=SkyCoord(ra[indices],dec[indices],unit='deg')
        centers=SkyCoord(u,v,unit='deg')
        truth=sources[:,None].separation(centers[None,:]).deg.min(axis=1)
    else:
        angle=np.deg2rad(ra[indices,None]-u)
        r=np.cos(np.deg2rad(dec[indices,None]))
        p=np.cos(np.deg2rad(v))
        truth=np.rad2deg(np.sqrt((r-p)**2+4.*r*p*np.sin(.5*angle)**2)).min(axis=1)
    np.testing.assert_allclose(truth,x[indices],atol=1.e-10,rtol=0.)
    full,_=distance(ra,dec,kind,1.)
    np.testing.assert_allclose(x,full,atol=1.e-10,rtol=0.)
    return len(indices),abs(truth-x[indices]).max()


def excess(peak,error):
    return np.sqrt(np.maximum(error**2-(.03*peak)**2,0.))


def data(v,area,case):
    tag='sumss' if area=='extension' else 'overlap'
    z=m.sample(v,tag,case)
    keep=np.ones(len(z.i),bool) if area=='overlap' else z.dec< -40.
    idx=z.i[keep]
    ra,dec=z.ra[keep],z.dec[keep]
    f=z.flux[keep]
    key=s.region(ra,9 if case=='local' else 18)*1000+np.floor((dec+50.)*(4 if case=='fine' else 2))
    u=np.log(f/50.)
    a1,a2=ra,dec
    if case=='alternate':
        a1,a2=v['s_ra'][idx],v['s_dec'][idx]
    noise=excess(v['s_flux_36_cm'][idx],v['s_flux_36_cm_error'][idx])
    names=[*z.names,'noise','positive','dec']
    y=np.column_stack([z.y[keep],noise,noise>0.,dec])
    return idx,ra,dec,a1,a2,key,np.column_stack([u,u*u]),y,names


def residuals(z,cov,strata):
    """Residualize all phase predictors together, for slope-only rotations."""
    labels,i=np.unique(strata,return_inverse=True)
    n=np.bincount(i)
    def center(t):
        return t-q.grouped(t,i,len(n))[i]/n[i,None]
    x=center(cov)
    y=center(z)
    return y-x@np.linalg.lstsq(x,y,rcond=None)[0]


def sweep(x,y,cov,key):
    r=residuals(x,cov,key)
    return (r.T@y)/np.sum(r*r,axis=0)[:,None]


def one(v,area,case,kind,out):
    idx,ra,dec,u,w,strata,cov,y,names=data(v,area,case)
    x,j=distance(u,w,kind)
    base=dict(area=area,case=case,metric=kind,n=len(x))
    check_n,err=check(u,w,kind,x)
    out['support'].append(dict(**base,fields=len(np.unique(j)),checked=check_n,discrepancy=err,
           max_r=x.max(),r10=np.quantile(x,.1),r50=np.median(x),r90=np.quantile(x,.9),
           above=np.mean(x>1.3),d_med=np.median(dec)))
    rec={k:[] for k in names}
    for scale in m.r.a.GRID if case=='main' else m.r.a.GRID[:1]:
        h=q.regression(np.column_stack([x*x,cov]),y,strata,s.region(ra,*scale))
        if scale==(6,0):
            baseline=h.value
        n=len(h.parent)
        for i,name in enumerate(names):
            val=h.value[i]
            se=h.se[i]
            critical=t.isf(.05/8.,n-1)
            entry=dict(**base,term=name,width=scale[0],offset=scale[1],regions=n,
                  max_share=h.share.max(),value=val,se=se,low=val-critical*se,high=val+critical*se,
                  min_delete=h.delete[:,i].min(),max_delete=h.delete[:,i].max())
            rec[name].append(entry)
            if case=='main':
                out['grid'].append(entry)
    for name,values in rec.items():
        first=values[0]
        out['main'].append(dict(**base,term=name,
             primary=int(case=='main' and kind=='sphere' and name in KEYS[area]),
             value=first['value'],se=first['se'],max_se=max(k['se'] for k in values),
             low=min(k['low'] for k in values),high=max(k['high'] for k in values),
             min_delete=min(k['min_delete'] for k in values),max_delete=max(k['max_delete'] for k in values)))
    if case=='main':
        phases=np.arange(48)/48.
        r2=np.column_stack([distance(u,w,kind,phase)[0]**2 for phase in phases])
        co=sweep(r2,y,cov,strata)
        np.testing.assert_allclose(co[0],baseline,atol=1.e-8)
        for phase,vector in zip(phases,co,strict=True):
            for name,value in zip(names,vector,strict=True):
                out['phase'].append(dict(**base,phase=phase,term=name,value=value))
    return np.column_stack([v['s_ra'][idx],v['s_dec'][idx]])


def run():
    result={k:[] for k in ['main','grid','phase','support']}
    measured={}
    for area in KEYS:
        v=g.collect() if area=='overlap' else m.singles()
        for case in CASES+(['faint'] if area=='overlap' else []):
            for kind in TRANSFORM if case=='main' else TRANSFORM[:1]:
                if area=='extension' and case=='alternate':
                    continue
                pos=one(v,area,case,kind,result)
                if case=='main':
                    measured[area]=pos
        print(area,len(measured[area]),flush=True)
    # The two primary samples must share no SUMSS coordinates.
    if set(map(tuple,measured['overlap']))&set(map(tuple,measured['extension'])):
        raise ValueError('coordinate overlap')
    for k,rows in result.items():
        write(k,rows)
    print(pd.DataFrame(result['main']).query('primary==1').to_string(index=False),flush=True)


if __name__=='__main__':
    run()
