"""Out-of-field verification of X-ray harmonic angle conventions, no ACT signal used."""
import argparse
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from .fetch import CAL_TILES, DERIVED, ROOT, raw
from .tiles import calibration
from .catalog import table, id_match, r500_arcmin
from .geometry import destination, modes

TEMPLATES = [('SLOSH',1,-1),('ELLIPTICITY',2,1),('M1',1,1j),('M2',2,1j),('M3',3,1j),('M4',4,1j)]


def counts_map(im, wcs, ra, dec, scale):
    """Raw count harmonics from sky rings in two apertures. For sign calibration only."""
    r = (np.arange(80)+.5)/100
    phi = np.arange(256)*(2*np.pi/256)
    a,d = destination(ra,dec,r[:,None]*scale,phi)
    x,y = wcs.world_to_pixel_values(a,d)
    v = map_coordinates(im, (y,x), order=1, output=np.float64, cval=np.nan)
    c = modes(v)
    # A nearly isotropic background cancels in angular orders m>0.
    return np.array([np.average(c[r>=lo],axis=0,weights=r[r>=lo]) for lo in [.05,.3]])


def extract():
    with table('xray') as x:
        selected = np.where(calibration(x))[0]
        scales = r500_arcmin(x['BEST_Z'], x['R500'])
        tile = np.array([i[5:11] for i in x['DETUID']])
        ids,coef = [],[]
        for key in CAL_TILES:
            with fits.open(raw(key),memmap=False) as h:
                w = WCS(h[0].header, fix=False)
                for k in selected[tile[selected]==key]:
                    ids.append(str(x['DETUID'][k]))
                    coef.append(counts_map(h[0].data,w,x['RA_XFIT'][k],x['DEC_XFIT'][k],scales[k]))
        np.savez(DERIVED/'calibration.npz',detuid=np.array(ids),c=np.array(coef))


def evaluate():
    data = np.load(DERIVED/'calibration.npz')
    results=[]
    with table('morph') as t:
        k=id_match(data['detuid'],t['DETUID'])
        for j,(name,m,prefactor) in enumerate(TEMPLATES):
            # Direction at large radius for m=1 to reduce the effect of the fitted center.
            c=data['c'][:,int(m==1),m]
            theta=np.deg2rad(t[name+'_THETA'][k].astype(float))
            ok=np.isfinite(c+theta)&(np.abs(c)>0)
            u=c[ok]/np.abs(c[ok])
            for sign in [-1,1]:
                p=prefactor*np.exp(sign*1j*m*theta[ok])
                aligned=u*p.conj()
                results.append(dict(template=name,m=m,theta_sign=sign,n=len(u),cosine=aligned.real.mean(),
                                    se=aligned.real.std(ddof=1)/np.sqrt(len(u)),sine=aligned.imag.mean(),
                                    sine_se=aligned.imag.std(ddof=1)/np.sqrt(len(u)),
                                    offset_phase_deg=np.rad2deg(np.angle(aligned.mean()))))
    df=pd.DataFrame(results)
    df.to_csv(ROOT/'results/calibration.csv',index=False,float_format='%.8g')
    print(df.round(3).to_string(index=False))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reuse',action='store_true')
    args=parser.parse_args()
    if not args.reuse:
        extract()
    evaluate()
