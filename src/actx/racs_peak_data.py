"""Z112. Paired peak and integrated measurements on the nominal 25 arcsec beam."""
import numpy as np
import pandas as pd
from . import racs_width_transfer as u
from .compact import ROOT,write_csv

d,f=u.d,u.f
L=np.log(1367.5/887.5)
AREAS=['north','south','spt','at20']
MODELS=['total','color','peak','mean','both','linear']
GAINS=[('color','total'),('peak','total'),('mean','total'),('both','mean'),('both','color'),
       ('linear','total'),('color','peak')]


def write(key,rows):
    write_csv(ROOT/'results'/('racs_peak_'+key+'.csv'),pd.DataFrame(rows))


def measurements(t1,t2,p1,p2):
    v=np.array([t1,t2,p1,p2],float)
    if not np.isfinite(v).all() or (v<=0.).any():
        raise ValueError('bad peak/total data')
    a,b,c,e=v
    total=np.log(b/a)/L
    peak=np.log(e/c)/L
    r1,r2=np.log(a/c),np.log(b/e)
    color=r1-r2
    np.testing.assert_allclose(color,L*(peak-total),atol=1.e-12,rtol=0.)
    return total,peak,color,.5*(r1+r2)


def collect(extra=False):
    w=u.sample()
    x=u.e.b.matched()
    ix=w['index'].values
    z=d.mid.collect().set_index('id').loc[w.mid_id]
    np.testing.assert_array_equal(w.r1,x['id'][ix])
    p1=x['peak'][ix]
    p2=z.peak_flux.values
    total,peak,k,v=measurements(w.flux,z.total_flux,p1,p2)
    np.testing.assert_allclose(total,w.Am1,atol=1.e-11)
    np.testing.assert_allclose(w.wide.values,w.flux.values/p1,atol=1.e-11)
    np.testing.assert_allclose(w.mid_wide.values,z.total_flux.values/p2,atol=1.e-11)
    if not w.mid_id.is_unique or not w.r1.is_unique or len(w)!=23907:
        raise ValueError('membership')
    w=w.assign(peak1=p1,peak2=p2,alphaT=total,alphaP=peak,K=k,V=v,
               snr1=p1/w.noise,shape1=(x['major'][ix]*x['minor'][ix])/625.)
    if extra:
        from . import racs_at20_sample as t
        w=t.attach(w,t.a.collect())[0]
    return w


def sky(w,area):
    if area in ['north','south']:
        mask=w[area].values
        y=w.act_site_on.values
    elif area=='spt':
        mask=w.spt.values
        y=w.spt_sync_on.values
    elif area=='at20':
        mask=np.ones(len(w),bool)
        y=w.at20.values
    else:
        raise ValueError('footprint')
    if not np.isin(y[mask],[0,1]).all():
        raise ArithmeticError('central labels')
    return w[mask].reset_index(drop=True),y[mask].astype(float)


def base(flux,alpha):
    x=np.log(flux/50.)
    a=np.clip(alpha,-1.8,.9)+.7
    h=np.maximum(a-.2,0.)
    return np.column_stack([np.ones(len(x)),x,a,x*x,a*a,x*a,h,x*h,a*h])


def addition(key,design):
    k=np.clip(key/.05,-3.,3.)
    return np.column_stack([k,k*k,k*design[:,1],k*design[:,2]])


def designs(w):
    t=base(w.flux.values,w.alphaT.values)
    peak=base(w.peak1.values,w.alphaP.values)
    k=addition(w.K.values,t)
    mean=addition(w.V.values,t)
    return [t,np.c_[t,k],peak,np.c_[t,mean],np.c_[t,mean,k],np.c_[t,k[:,0]]]


def summarize(w,area):
    v,y=sky(w,area)
    a=v.alphaT.values
    b=v.alphaP.values
    k=v.K.values
    diff=np.log(v.wide/v.shape1).values
    rows=[]
    fold=d.s.s.region(v.ra.values,18)%5
    for j in [-1,*np.unique(fold)]:
        for name,h in [('all',np.ones(len(v),bool)),('flat',a>=-.5),('steep',a<-.5)]:
            g=h if j<0 else h&(fold==j)
            z=v[g]
            if not g.any():
                continue
            rows.append(dict(area=area,fold=j,band=name,n=g.sum(),events=int(y[g].sum()),
                       covered=z.tile.nunique(),n1=(z.mid_flag==1).sum(),mid_S=(z.mid_code=='S').sum(),
                       flat_total=(a[g]>=-.5).sum(),flat_peak=(b[g]>=-.5).sum(),
                       to_steep=((a[g]>=-.5)&(b[g]<-.5)).sum(),to_flat=((a[g]<-.5)&(b[g]>=-.5)).sum(),
                       median1=z.wide.median(),median2=z.mid_wide.median(),correlation=np.corrcoef(a[g],b[g])[0,1],
                       median_k=np.median(k[g]),mean_k=k[g].mean(),low=np.quantile(k[g],.025),
                       high=np.quantile(k[g],.975),sd=k[g].std(),clipped=(abs(k[g])>.15).sum(),
                       medianV=z.V.median(),max_K=abs(k[g]).max(),
                       identity=abs(L*(b[g]-a[g])-k[g]).max(),first_error=abs(diff[g]).max()))
    return rows


def run():
    w=collect(True)
    data=pd.DataFrame([row for area in AREAS for row in summarize(w,area)])
    write('sample',data)
    print(data[(data.fold==-1)&(data.band=='all')].T.to_string())


if __name__=='__main__':
    run()
