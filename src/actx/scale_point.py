"""V4c. Limits of the point-response comparison including beam and centering changes."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from astropy.io import fits
from astropy.coordinates import angular_separation
from .scale_fields import BEAM,ARCMIN
from .scale_fields import FOLDER
from .matched_maps import Y,COHORTS
from .scale_analysis import aperture_ratio,band_ratio,OUT
from .ratios import fieller
from .mark_pressure import aperture
from .fetch import raw

CONV=np.sqrt(8.*np.log(2.))


def offset_ratio(offset,sigma=BEAM):
    r=sigma**2+np.array([.75,1.5,3.])**2
    v=np.exp(-.5*offset**2/r)/r
    return (v[1]-v[2])/(v[0]-v[2])


def effective_width(r):
    """Invert two-aperture ratio only on the centered Gaussian model family."""
    if not aperture_ratio()-1.e-12<=r<.8:
        return np.nan
    return np.sqrt(max(0.,(2.25*r-.45)/(.8-r)-BEAM**2))


def point_grid(dec,seed,average=1,n=80):
    """Inject sources in a strip of the true CAR geometry and use the same aperture engine."""
    h=fits.getheader(raw('cib4'))
    h['NAXIS2']=101
    h['CRPIX2']=51.-dec/h['CDELT2']
    ny,nx=h['NAXIS2'],h['NAXIS1']
    grid=np.arange(200,nx-200,400)[:n]
    if len(grid)!=n:
        raise ValueError('Too many sources')
    rng=np.random.default_rng(seed)
    x=grid+rng.uniform(-.5,.5,n)
    y=50.+rng.uniform(-.5,.5,n)
    ra=h['CRVAL1']+(x+1.-h['CRPIX1'])*h['CDELT1']
    lat=(y+1.-h['CRPIX2'])*h['CDELT2']
    img=np.zeros((ny,nx),dtype='>f4')
    # Only the central 7 arcmin need to be populated for a 1.6 arcmin FWHM Gaussian.
    grid_x=grid[:,None,None]+np.arange(-34,35)[None,None,:]
    grid_y=50+np.arange(-16,17)[None,:,None]
    value=np.zeros((n,33,69))
    step=(np.arange(average)+.5)/average-.5
    for i in step:
        xrel=np.deg2rad((grid_x+i-x[:,None,None])*h['CDELT1'])
        for j in step:
            delta=np.deg2rad((grid_y+j+1-h['CRPIX2'])*h['CDELT2'])
            sep=angular_separation(0.,np.deg2rad(lat[:,None,None]),xrel,delta)/ARCMIN
            value+=np.exp(-.5*(sep/BEAM)**2)/average**2
    img[grid_y,grid_x]=value
    out=aperture(ra,lat,h,[img,img,img])[:,:,0]
    return (out[:,1]-out[:,2])/(out[:,0]-out[:,2])


def flat_ratio(cut,sigma=BEAM):
    x=(np.array([.75,1.5,3.])**2+sigma**2)
    R=-np.expm1(-.5*cut**2*ARCMIN**2*x)/x
    return (R[1]-R[2])/(R[0]-R[2])


def pair(file,key,order,labels):
    col=list(file['names'])
    j=list(file['orders']).index(order)
    k=[col.index(key+'_'+h) for h in labels]
    m=file['mean'][k,j]
    s=file['scores'][:,k,j]
    return m,s.T@s*len(s)/(len(s)-1)


def ratios(m,c,B):
    v,h=m
    typ,lo,hi=fieller(v,h,c,B)
    r=v/h
    spread=effective_width(r)
    delta=brentq(lambda q:offset_ratio(q)-r,0.,2.) if aperture_ratio()<=r<offset_ratio(2.) else np.nan
    return dict(mid=v,core=h,ratio=r,kind=typ,lo=lo,hi=hi,extra_sigma=spread,
                sigma_low=effective_width(max(aperture_ratio(),lo)) if typ=='bounded' and hi>=aperture_ratio() else np.nan,
                sigma_high=effective_width(hi) if typ=='bounded' else np.nan,
                fixed_offset=delta)


def sensitivity(m,c,ratio):
    v=np.array([1.,-ratio])
    z=v@m
    se=np.sqrt(v@c@v)
    return dict(eta=ratio,estimate=z,se=se,t=z/se)


def main():
    sampling=[]
    profiles=[]
    change=[]
    for i,dec in enumerate([0.,-24.,-48.,-60.,18.]):
        for n in [1,4]:
            eta=point_grid(dec,60930+i,n)
            sampling.append(dict(dec=dec,n=len(eta),samples=n*n,mean=eta.mean(),sd=eta.std(),
                                 minimum=eta.min(),maximum=eta.max(),nominal=aperture_ratio()))
    for name in COHORTS:
        for variant in ['base','deep','clean','cib']:
            with np.load(FOLDER/f'contrast_{name}_{variant}.npz') as f:
                for o in f['orders']:
                    for key in list(Y):
                        m,c=pair(f,key,o,['mid','core'])
                        meta=dict(cohort=name,sample=variant,ordering=o,field=key)
                        profiles.append(dict(**meta,**ratios(m,c,len(f['block']))))
                        if variant!='base':
                            continue
                        for sigma in [0.,.2,.4,.6,.8,1.,1.25,1.5]:
                            eta=aperture_ratio(np.hypot(BEAM,sigma))
                            change.append(dict(**meta,variation='spread',parameter=sigma,**sensitivity(m,c,eta)))
                        for width in [1.4,1.5,1.7,1.8,2.0,2.4]:
                            change.append(dict(**meta,variation='fwhm',parameter=width,
                                               **sensitivity(m,c,aperture_ratio(width/CONV))))
                        for cap in [6000,8000,11000,17000]:
                            change.append(dict(**meta,variation='cap',parameter=cap,
                                               **sensitivity(m,c,flat_ratio(cap))))
                    if variant!='base':
                        continue
                    for key in ['baseline','tonly','polonly','curl','diff_f150_f090']:
                        m,c=pair(f,key,o,['long','short'])
                        meta=dict(cohort=name,sample=variant,ordering=o,field=key)
                        for sigma in [0.,1.,2.,3.,4.,6.,8.,12.]:
                            eta=band_ratio(np.hypot(BEAM,sigma))
                            change.append(dict(**meta,variation='spread',parameter=sigma,**sensitivity(m,c,eta)))
                        for frac in [.5,.75,1.25,1.5,2.]:
                            change.append(dict(**meta,variation='differential',parameter=frac,
                                               **sensitivity(m,c,band_ratio()*frac)))
    a=pd.DataFrame(profiles)
    print(a[(a.cohort=='main')&(a['sample']=='base')&(a.ordering=='M')].round(4).to_string(index=False))
    print(pd.DataFrame(sampling).round(7).to_string(index=False))
    for key,rows in [('inject',sampling),('ratio',profiles),('point',change)]:
        pd.DataFrame(rows).to_csv(OUT/('scale_'+key+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    main()
