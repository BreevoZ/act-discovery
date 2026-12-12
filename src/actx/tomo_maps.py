"""V5. Aligned masked ACT lensing fields and DESI spectroscopic point-process tomography."""
from time import monotonic
import argparse
import numpy as np
import pandas as pd
import ducc0
from .initial_pairs import table
from .matched_maps import table as v1
from .matched_analysis import basic,OUT
from .lrg_catalog import catalog,DEPTH,DERIVED
from .los_sample import covered,keep
from .lensing import loc,mask_values,synth,WORKERS
from .angular_fields import VARIANTS,coefficients
from .scale_fields import bands,beam
from .mark_window import modes,window
from .measure import sky_blocks
from .bridge_measure import atomic,pairs

FOLDER=DERIVED/'tomography'
CAP=600
NSIDE=256
NZ=7
SPLIT=330143
SLICES=np.arange(4,12)/10.
DEPTHS={1:'weighted',0:'raw',3:'deep',4:'uniform'}


def redshifts(z):
    k=np.searchsorted(SLICES,z,side='right')-1
    if k.min()<0 or k.max()>=NZ:
        raise ValueError('Tracer outside grid')
    return k


def centers():
    a=table()
    a=a[basic(a)&((a.spec==1)|(a.z>.70))].copy().reset_index(drop=True)
    hold=pairs('photo')
    assert not a.id.isin(np.r_[hold.ida.values,hold.idb.values]).any()
    a['mask_value']=mask_values('baseline',a.ra.values,a.dec.values)[0]
    a['common']=a.id.isin(v1('main').id)
    assert (a.mask_value[a.common]>.99).all()
    a['test']=a.common|((a.spec==1)&(a.mask_value>.99))
    a['outside']=a.mask_value<1.e-4
    return a


def directions(rows,nside):
    hp=ducc0.healpix.Healpix_Base(nside,'RING')
    ix=np.arange(12*nside**2,dtype=np.int64)
    theta,phi=hp.pix2ang(ix,nthreads=WORKERS).T
    u=pd.DataFrame(dict(id=-1-ix,ra=np.rad2deg(phi),dec=90.-np.rad2deg(theta)))
    mid,deep=mask_values('baseline',u.ra.values,u.dec.values,[60.])
    u['mask_value']=mid
    u['extended']=deep
    q=u[mid>.99].copy()
    cov=covered(q,rows)
    q['guard8'],q['guard30']=cov.T
    return q[keep(cov)].reset_index(drop=True)


def weight(r,choice=1):
    if choice==1:
        return r[:,3]
    if choice==0:
        return np.ones(len(r))
    if choice==3:
        return r[:,3]*(r[:,4]>=3.)
    if choice==4:
        return r[:,6]
    raise ValueError('Unknown tracer weight')


def stable_sum(groups,weights,size=NZ):
    """Bound streaming roundoff in large catalogs with many repeated weights."""
    batch=32768
    return np.sum([np.bincount(groups[i:i+batch],weights[i:i+batch],minlength=size)
                   for i in range(0,len(groups),batch)],axis=0)


def signed(rows,choice=1):
    """Global normalizations, per slice. Inputs exclude the coverage guard from the field."""
    bins=redshifts(rows[:,2])
    c=rows[:,5].astype(int)
    w=weight(rows,choice)
    total=stable_sum(c*NZ+bins,w,size=3*NZ).reshape(3,NZ)
    if (total[:2]<=0.).any():
        raise ValueError('No tracer coverage')
    area=(c!=0).sum()/DEPTH*(np.pi/180.)**2
    table=pd.DataFrame(dict(z0=SLICES[:-1],z1=SLICES[1:],gal=total[0],random=total[1],
                            area=area,gal_factor=area/total[0],random_factor=-area/total[1]))
    coeff=np.array([area/total[0],-area/total[1],np.zeros(NZ)])
    norm=w*coeff[c,bins]
    np.testing.assert_allclose(stable_sum(bins,norm),0.,atol=5.e-12)
    return bins,norm,table


def longbands():
    return bands()[:2,:CAP+1]


def filtered(b,where):
    ell=modes(CAP)[0]
    return np.column_stack([synth(b*f[ell],where,CAP) for f in longbands()])


def act_maps(u,where):
    for name in VARIANTS:
        ell,b=coefficients(name,CAP)
        np.testing.assert_equal(ell,modes(CAP)[0])
        m=mask_values(name,u.ra.values,u.dec.values)[0] if name!='baseline' else u.mask_value.values
        k=m>.99
        h=np.full((len(u),2),np.nan)
        h[k]=filtered(b,where[k])
        atomic(FOLDER/('act_'+name+'.npz'),value=h,mask=m,ids=u.id.values)
        print(name,k.sum(),flush=True)


def tracer_maps(u,where,rows,choice,start,split=True):
    bins,w,info=signed(rows,choice)
    ell=modes(CAP)[0]
    np.testing.assert_equal(w[rows[:,5]==2],0.)
    tag=DEPTHS[choice]
    info.to_csv(FOLDER/('weights_'+tag+'.csv'),index=False)
    nsplit=2 if split else 1
    labels=np.random.default_rng(SPLIT).integers(nsplit,size=len(rows),dtype=np.int8)
    output=np.empty((len(u),NZ,2,nsplit))
    for j in range(NZ):
        for k in range(nsplit):
            h=(bins==j)&(labels==k)&(w!=0.)
            p=loc(rows[h,0],rows[h,1])
            alm=window(w[h]*nsplit,p,CAP)
            output[:,j,:,k]=filtered(alm*beam(ell),where)
        print(tag,j,round(monotonic()-start,1),flush=True)
    atomic(FOLDER/('spectra_'+tag+'.npz'),ids=u.id.values,positions=where,x=output,
           nsplit=nsplit,z=SLICES,seed=SPLIT)
    return info.assign(weight=choice)


def read():
    a,b=(pd.read_csv(FOLDER/(tag+'.csv'),float_precision='round_trip') for tag in ['centers','directions'])
    u=both(a,b)
    return a,b,u


def both(a,b):
    cols=['id','ra','dec','mask_value','guard8','guard30']
    u=pd.concat([a[cols],b[cols]],ignore_index=True)
    u['block']=sky_blocks(u.ra.values,u.dec.values)
    assert u.id.is_unique
    return u


def tracer(u,choice=1):
    with np.load(FOLDER/('spectra_'+DEPTHS[choice]+'.npz')) as q:
        np.testing.assert_equal(q['ids'],u.id.values)
        np.testing.assert_equal(q['positions'],loc(u.ra.values,u.dec.values))
        np.testing.assert_equal(q['z'],SLICES)
        return q['x']


def convergence(u,name='baseline'):
    with np.load(FOLDER/('act_'+name+'.npz')) as q:
        np.testing.assert_equal(q['ids'],u.id.values)
        return q['value'],q['mask']


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--only',choices=list(DEPTHS.values()))
    c=p.parse_args()
    start=monotonic()
    FOLDER.mkdir(exist_ok=True)
    rows=catalog()
    if c.only:
        a,b,u=read()
    else:
        a=centers()
        b=directions(rows,NSIDE)
        u=both(a,b)
        print('matched and calibration footprints',len(a),a.test.sum(),len(b),u.block.nunique(),flush=True)
        a.to_csv(FOLDER/'centers.csv',index=False)
        b.to_csv(FOLDER/'directions.csv',index=False)
    where=loc(u.ra.values,u.dec.values)
    if not c.only:
        act_maps(u,where)
    for choice in DEPTHS:
        if c.only and c.only!=DEPTHS[choice]:
            continue
        tracer_maps(u,where,rows,choice,start,choice==1)
    terms=[pd.read_csv(FOLDER/('weights_'+tag+'.csv')).assign(weight=k) for k,tag in DEPTHS.items()]
    pd.concat(terms).to_csv(OUT/'tomo_fields.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
