"""Z85. Mutual RACS-low1/low2 component matches and radio-only calibration."""
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import racs_data as r,racs_second as r2
from .compact import write_csv

o,d=r.o,r.d
AREAS=['south','north']
GROUPS=['S','M']
TARGETS=['main','faint']
CAP=np.log(1.5)


def write(name,rows):
    write_csv(o.ROOT/'results'/('racs_epochs_'+name+'.csv'),pd.DataFrame(rows))


def domain(dec,lat):
    return (dec>=-55.)&(dec< -25.)&(abs(lat)>20.)


def second():
    z=r2.collect()
    if z.isna().any().any() or not z.s_code.isin(GROUPS).all():
        raise ValueError('second input domain')
    mapping=dict(id='id',ra='ra',dec='dec_corr',native='dec',flux='total_flux',
       peak='peak_flux',sigma='e_total_flux',random='e_total_flux_pybdsf',noise='noise',
       radius='tile_sep',beam1='psf_maj',beam2='psf_min',axis='dc_maj_axis',flag='flag')
    v={k:z[name].values for k,name in mapping.items()}
    if np.any(v['peak']<=0.):
        raise ValueError('peak input')
    v['simple']=z.s_code.values=='S'
    v['field']=pd.factorize(z.field_id,sort=True)[0]
    return cKDTree(o.rb.xyz(v['ra'],v['dec'])),v


def audit(v,z,x,idx):
    j=x['row']
    edges=np.r_[np.linspace(0,len(idx)-1,26,dtype=int),np.argsort(abs(x['sep']-6.))[:18],
              np.argsort(abs(x['p_near']-90.))[:8],np.argsort(abs(x['near']-90.))[:8],
              np.argsort(np.minimum(v['ra'][idx],360.-v['ra'][idx]))[:9]]
    err=[]
    for l in np.unique(edges):
        i=idx[l]
        for a,k,b,p in [(v,i,z,j[l]),(z,j[l],v,i)]:
            dist=x['sep'][l]
            # Every candidate closer in angle is also in this declination interval.
            mask=abs(b['dec']-a['dec'][k])<=max(dist/3600.+1.e-6,.01)
            u=o.SkyCoord(a['ra'][k],a['dec'][k],unit='deg')
            loc=o.SkyCoord(b['ra'][mask],b['dec'][mask],unit='deg')
            sep=loc.separation(u).arcsec
            nearest=np.flatnonzero(mask)[np.argmin(sep)]
            if a is v or x['back'][l]:
                if nearest!=p:
                    raise ValueError('independent identity')
                err.append(abs(sep.min()-dist))
            elif nearest==p:
                raise ValueError('independent reverse')
    if max(err)>1.e-7:
        raise ArithmeticError('astrometric check')
    return len(np.unique(edges)),max(err)


@lru_cache(maxsize=1)
def matched():
    one=r.reference()
    two=second()
    v,z=one[1],two[1]
    coord=o.SkyCoord(v['ra'],v['dec'],unit='deg')
    lat=coord.galactic.b.deg
    i=np.flatnonzero(domain(v['dec'],lat))
    x=r.join(i,one,two)
    audits,error=audit(v,z,x,i)
    for k,w in v.items():
        x[k]=w[i]
    x['lat']=lat[i]
    if np.any(x['peak']<=0.):
        raise ValueError('first peak input')
    x['avg']=np.sqrt(x['flux']*x['p_flux'])
    x['lr']=np.log(x['p_flux']/x['flux'])
    x['pk']=np.log(x['p_peak']/x['peak'])
    x['wide']=x['flux']/x['peak']
    x['p_wide']=x['p_flux']/x['p_peak']
    x['close']=np.minimum(x['near'],x['p_near'])
    if len(np.unique(x['p_id'][x['back']]))!=x['back'].sum():
        raise ValueError('mutual ID')
    err=abs(abs(o.geo.vector(x['ra'],x['dec'],x['p_ra'],x['p_dec']))*60.-x['sep']).max()
    if err>1.e-7:
        raise ArithmeticError('distance check')
    print('radio',len(i),'direct',audits,'arcsec discrepancy',error,err,flush=True)
    return x


def pool(v):
    """Includes all sensitivity runs for which ACT measurements are required."""
    return (v['back']&(v['sep']<=15.)&(v['flux']>=15.)&(v['p_flux']>=15.))


def cuts(v,group,case='main'):
    labels={'S':v['p_simple'],'M':~v['p_simple'],'all':np.ones(len(v['ra']),bool)}
    limit={'tight':3.,'loose':10.}.get(case,6.)
    gap={'narrow':60.,'far':150.}.get(case,90.)
    compact={'small':1.07,'broad':1.20}.get(case,1.12)
    return dict(mutual=v['back'],position=v['sep']<=limit,flux1=v['flux']>=15.,
        flux2=v['p_flux']>=15.,isolated1=v['near']>gap,isolated2=v['p_near']>gap,
        first_one=v['n']==1,first_size=v['wide']<compact,
        second_flag=v['p_flag']==(1 if case=='resolved' else 0),code=labels[group])


def geometry(v):
    return o.rb.xyz(v['ra'],v['dec'])


def local(xyz,indices,ref,values,number=50,minimum=20,radius=5.):
    """Leave each target out. Median of up to number neighbors within radius."""
    if minimum>number or minimum<=0 or len(np.unique(ref))!=len(ref):
        raise ValueError('reference size')
    n=len(indices)
    shape=(n,values.shape[1])
    estimate=np.full(shape,np.nan)
    reach=np.full(n,np.nan)
    size=np.zeros(n,dtype=int)
    if len(ref)<minimum:
        return estimate,size,reach
    tree=cKDTree(xyz[ref])
    k=list(range(1,min(number+1,len(ref))+1))
    for start in range(0,n,2048):
        block=slice(start,start+2048)
        ii=indices[block]
        dist,j=tree.query(xyz[ii],k=k,workers=3)
        j=ref[j]
        angle=d.arcsec(dist)/3600.
        mask=(j!=ii[:,None])&(angle<=radius)
        mask&=np.cumsum(mask,axis=1)<=number
        count=mask.sum(axis=1)
        size[block]=count
        ok=count>=minimum
        if not ok.any():
            continue
        reach[block][ok]=np.where(mask,angle,0.).max(axis=1)[ok]
        w=np.where(mask[ok,:,None],values[j[ok]],np.nan)
        estimate[block][ok]=np.nanmedian(w,axis=1)
    return estimate,size,reach


def calibrated(v,group,case='main',omit=None):
    i=np.flatnonzero(np.logical_and.reduce(list(cuts(v,group,case).values())))
    if not pool(v)[i].all():
        raise ValueError('unexpected target')
    sel=(v['avg'][i]>=20.)&(v['avg'][i]<500.)
    if omit is not None:
        sel&=~omit[i]
    ref=i[sel]
    n={'local25':25,'local80':80}.get(case,50)
    correction,count,radius=local(geometry(v),i,ref,np.c_[v['lr'],v['pk']],number=n)
    return i,correction,count,radius
