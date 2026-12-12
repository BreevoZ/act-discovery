"""T and T2. Source FITS query, explicit KKT solve and a second pressure calculation."""
import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from astropy.io import fits
from astropy.wcs import WCS
from .fetch import raw
from .external_maps import inputs
from .response_analysis import OPTICAL,OUT
from .external_stats import Experiment
from .external_analysis import spectroscopic
from .pivotal_recheck import recompute
from .location_verify import query
from .measure import sky_blocks
from .edge_analysis import fields


def radius_check(a):
    x,n=recompute(a)
    x=x['separated']
    i,r,z,w,e=query(a)
    q=r*np.exp(2./3.*e[i])
    u=np.abs((z-a.ref.values[i])/(1.+a.ref.values[i]))
    m=(np.abs(q-1.)<.10)&(u>=.01)&(u<.05)
    target=w[m]*np.sign(1.-q[m])*(40.-600.*np.abs(q[m]-1.))
    step=np.bincount(i[m],weights=target,minlength=len(a))
    return np.column_stack([x[:,0]-x[:,1],step])


def pressure(a,n=1024):
    """Use official WCS and separations at native pixel centers with no C++ evaluator."""
    ra,dec=a.ra.values,a.dec.values
    rng=np.random.default_rng(98346)
    ids=rng.choice(len(a),n,replace=False)
    val=[]
    with fits.open(raw('cib4'),memmap=True) as hdul:
        im=hdul[0].data
        w=WCS(hdul[0].header,fix=False)
        x,y=w.world_to_pixel_values(ra[ids],dec[ids])
        for h,j in enumerate(ids):
            i0=round(x[h])
            j0=round(y[h])
            col=int(np.ceil(35./np.cos(np.radians(dec[j]))))
            xx,yy=np.meshgrid(np.arange(i0-col,i0+col+1),np.arange(j0-35,j0+36))
            lon,lat=w.pixel_to_world_values(xx,yy)
            r=angular_separation(np.radians(lon),np.radians(lat),np.radians(ra[j]),
                                 np.radians(dec[j]))*10800./np.pi
            # Astropy WCS can mark pixels across a 360-degree seam as NaN.
            if not np.isfinite(r).all():
                lon,lat=w.pixel_to_world_values(xx%im.shape[1],yy)
                r=angular_separation(np.radians(lon),np.radians(lat),np.radians(ra[j]),
                                     np.radians(dec[j]))*10800./np.pi
            if not np.isfinite(r).all() or (yy<0).any() or (yy>=len(im)).any():
                raise ValueError('Incomplete image stamp')
            v=im[yy,xx%im.shape[1]].astype(float)*1.e6
            f=[]
            for sigma in [.75,3.]:
                weight=np.exp(-.5*(r/sigma)**2)*np.cos(np.deg2rad(lat))
                weight[r>5.5*sigma]=0.
                f.append(np.average(v,weights=weight))
            val.append(f[0]-f[1])
    return ids,np.array(val)


def residual(a,values):
    groups=[a.spec.values,a.source.values,np.minimum(np.trunc(np.round(10.*a.z.values,6)),10.)]
    frame=pd.DataFrame(values)
    return (frame-frame.groupby(groups).transform('mean')).values


def fit(a,y,h):
    raw=residual(a,np.column_stack([a[OPTICAL],y,h]))
    X=raw[:,:4]
    H=X.T@raw[:,5:]
    C=X.T@X
    mat=np.block([[C,H],[H.T,np.zeros((2,2))]])
    return np.linalg.solve(mat,np.r_[X.T@raw[:,4],0.,0.])[:4]


def verify():
    exp=Experiment(store=True)
    train=exp.a[exp.keep].reset_index(drop=True)
    y=exp.fields['y'][0][exp.keep]
    block=sky_blocks(train.ra.values,train.dec.values)
    a,g=inputs()
    d,z=spectroscopic(exp,block)
    combined=pd.concat([train,d[d.external]],ignore_index=True)
    h=radius_check(combined)
    records=[]
    def compare(what,value,reference,tol=1.e-8):
        err=abs(reference-value)
        print(what,len(value),err.max(),flush=True)
        np.testing.assert_allclose(reference,value,atol=tol,rtol=0.)
        records.append(dict(check=what,n=len(value),max_error=err.max(),rms_error=np.sqrt((err**2).mean())))
    compare('edges',h,np.vstack([exp.edge[exp.keep],z[d.external.values]]),1.e-7)
    coef=fit(train,y,h[:len(train)])
    results=pd.read_csv(OUT/'response_fits.csv')
    w=results.query("field=='y' and d==4 and fit=='apparent' and model=='both'")
    compare('pressure_coef',coef,w[['b_M','b_N','b_R','b_BCG']].values[0])
    for tag,t,u in [('training',train,y),('external',a[a.external],fields(g)['y'][0][a.external.values])]:
        j,v=pressure(t)
        compare('aperture_'+tag,v,u[j],1.e-7)
    out=pd.read_csv(OUT/'external_associations.csv').query("model=='both'").set_index('field')
    for key in ['x','q','y','k']:
        if key in ('x','q'):
            f=d[d.external]
            mark=h[len(train):,int(key=='q')]
        else:
            v,m=fields(g)[key]
            k=a.external.values&m
            f=a[k]
            mark=v[k]
        xv=residual(f,np.column_stack([f[OPTICAL].values@coef,mark]))
        value=xv[:,0]@xv[:,1]/len(f)/xv[:,0].std()
        compare('held_'+key,np.array([value]),np.array([out.loc[key,'value']]))
    pd.DataFrame(records).to_csv(OUT/'external_verify.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    verify()

