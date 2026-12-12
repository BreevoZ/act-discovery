"""Make a fully external X-ray sample and measure linear SZ harmonics in sky rings."""
import argparse
import hashlib
import time
import numpy as np
import pandas as pd
from astropy.io import fits
from .fetch import raw, DERIVED, ROOT
from .catalog import table, id_match, r500_arcmin
from .geometry import car_xy, destination, sample, modes, ARCMIN

R = (np.arange(80)+.5)/40
PRIMARY = ['SLOSH','ELLIPTICITY','M3','M4']
SHAPES = PRIMARY + ['M1','M2']


def sky_blocks(ra, dec, width=6, offset=0):
    """Approximately equal-area geographic cells, with RA wrap and optional offset in degrees."""
    latidx = np.floor((dec+90-offset)/width).astype(int)
    latmid = (latidx+.5)*width-90+offset
    nlon = np.maximum(1,np.rint(np.cos(np.deg2rad(latmid))*360/width)).astype(int)
    return latidx*1000 + np.floor(((ra-offset)%360)*nlon/360).astype(int)


def held_out(block):
    return np.array([hashlib.sha256(str(int(b)).encode()).digest()[0]%2 == 1 for b in block])


def mask_extrema(key, ra, dec, radius):
    """Min and max among all CAR pixel centers in each spherical aperture."""
    result = np.zeros((len(ra),2),float)
    with fits.open(raw(key), memmap=True) as hdul:
        h, im = hdul[0].header, hdul[0].data
        x,y=car_xy(h,ra,dec)
        dlat=np.deg2rad(h['CDELT2'])
        dlon=abs(np.deg2rad(h['CDELT1']))
        ny,nx=im.shape
        for j,(u,v,d,r) in enumerate(zip(x,y,np.deg2rad(dec),radius*ARCMIN)):
            dy=r/dlat
            if v-dy<0 or v+dy>ny-1:
                continue
            dx=np.arcsin(np.sin(r)/np.cos(d))/dlon
            ix=np.arange(np.ceil(u-dx),np.floor(u+dx)+1,dtype=int)
            iy=np.arange(np.ceil(v-dy),np.floor(v+dy)+1,dtype=int)
            delta=(iy[:,None]-v)*dlat
            hav=np.sin(delta/2)**2+np.cos(d)*np.cos(d+delta)*np.sin((ix-u)*dlon/2)**2
            ind=np.where(hav<=np.sin(r/2)**2)
            vals=im[iy[ind[0]],ix[ind[1]]%nx]
            result[j,:]=(vals.min(),vals.max())
    return result


def preselect():
    """Apply X-ray + geometry cuts only. Preserve counts after each step."""
    with table('xray') as x:
        names=['DETUID','NAME','RA','DEC','RA_XFIT','DEC_XFIT','PCONT','BEST_Z','CTS500',
               'R500','M500','L500','EXT_LIKE','DET_LIKE_0','BEST_Z_TYPE','EXP','KT','MGAS500']
        df=pd.DataFrame({n:np.asarray(x[n],dtype=x[n].dtype.newbyteorder('=')) for n in names})
    assert df.DETUID.is_unique
    df['theta']=r500_arcmin(df.BEST_Z.values,df.R500.values)
    flow={'eRASS1':len(df)}
    for label,good in [
            ('0.05<=z<0.8', (df.BEST_Z>=.05)&(df.BEST_Z<.80)),
            ('PCONT<=0.1', (df.PCONT>=0)&(df.PCONT<=.1)),
            ('CTS500>=50', df.CTS500>=50),
            ('2.5<=theta<=12', df.theta.between(2.5,12)),
            ('valid XFIT', df.RA_XFIT.between(0,360)&df.DEC_XFIT.between(-90,90))]:
        df=df.loc[good.reindex(df.index)].copy()
        flow[label]=len(df)
    df['mask_min']=mask_extrema('mask',df.RA_XFIT.values,df.DEC_XFIT.values,2*df.theta.values)[:,0]
    df=df.loc[df.mask_min>.99].reset_index(drop=True)
    flow['wide mask >0.99 through 2R500']=len(df)
    df['block']=sky_blocks(df.RA_XFIT.values,df.DEC_XFIT.values)
    df['holdout']=held_out(df.block)
    return df,flow


def catalog():
    df,flow=preselect()
    with table('morph') as m:
        idx=id_match(df.DETUID,m['DETUID'])
        add={name:m[name][idx].astype(float) for name in m.names if name not in ('NAME','DETUID')}
        df=pd.concat([df,pd.DataFrame(add)],axis=1)
    valid=np.ones(len(df),bool)
    for key in PRIMARY:
        valid &= np.isfinite(df[key+'_THETA']) & (np.abs(df[key+'_THETA'])<1e4)
    df=df.loc[valid].reset_index(drop=True)
    flow['finite primary shapes']=len(df)
    pd.Series(flow,name='remaining').rename_axis('cut').to_csv(ROOT/'results/sample_flow.csv')
    df.to_csv(DERIVED/'sample.csv',index=False)
    print(flow,df.holdout.value_counts(),flush=True)
    return df


def read_sample():
    return pd.read_csv(DERIVED/'sample.csv',float_precision='round_trip')


def ring_data(key,ra,dec,scale,r=R,angular=128,cubic=False,batch=40,maximum=6):
    """Return ring coefficients in 10⁻⁶ Compton-y units or µK for the tSZ-nulled T map."""
    phi=np.arange(angular)*(2*np.pi/angular)
    results=[]
    ra,dec,scale=map(np.asarray,(ra,dec,scale))
    with fits.open(raw(key), memmap=True) as f:
        im,h=f[0].data,f[0].header
        for idx in range(0,len(ra),batch):
            j=slice(idx,idx+batch)
            a,d=destination(ra[j,None,None],dec[j,None,None],scale[j,None,None]*r[:,None],phi)
            x,y=car_xy(h,a,d)
            values=sample(im,x,y,cubic=cubic)
            results.append(modes(values,maximum)*(1. if key=="tsznull" else 1.e6))
    return np.concatenate(results)


def annulus(c, lo=.3, hi=.8, r=R):
    keep=(r>=lo)&(r<hi)
    return np.average(c[:,keep],weights=r[keep],axis=1)


def save(key,df,tag='',cubic=False,ra='RA_XFIT',dec='DEC_XFIT',angular=128):
    tic=time.monotonic()
    c=ring_data(key,df[ra],df[dec],df.theta,cubic=cubic,angular=angular)
    assert np.all(np.isfinite(c))
    np.savez(DERIVED/f'{key}{tag}.npz',detuid=np.array(df.DETUID,dtype=str),c=c,r=R)
    print(key+tag,c.shape,round(time.monotonic()-tic,2),'s',flush=True)


def load(key,df):
    with np.load(DERIVED/f'{key}.npz') as f:
        assert np.array_equal(f['detuid'],df.DETUID) and np.array_equal(R,f['r'])
        return f['c']


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('keys',nargs='*')
    p.add_argument('--sample',action='store_true')
    args=p.parse_args()
    df=catalog() if args.sample else read_sample()
    for k in args.keys:
        if k=='cubic':
            save('y',df,'_cubic',True,angular=256)
        elif k=='detect':
            save('y',df,'_detect',ra='RA',dec='DEC')
        else:
            save(k,df)
