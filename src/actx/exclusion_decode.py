"""Decode the compact ACT DR6.02 source masks. Requires NumPy only.

The arrays are the excluded pixels on the native mask grid. In the original
unscaled FITS image these have value 129 and all others have value 128.
"""
from pathlib import Path
import numpy as np

PATH=Path(__file__).resolve().parents[2]/'results'/'exclusion_centers.npy'
NY,NX=10320,43200
STRIDE=NY*NX
STEP=np.pi/21600.
NOMINAL=(3,6,10)


def unpack(codes):
    if (codes.dtype!=np.dtype('<u4') or codes.ndim!=1 or not len(codes) or
            np.any(codes[1:]<=codes[:-1]) or codes[-1]>=3*STRIDE):
        raise ValueError('invalid list of native ACT centers')
    key,pixel=np.divmod(codes.astype(np.int64),STRIDE)
    y,x=np.divmod(pixel,NX)
    nominal=np.array(NOMINAL)[key]
    if (np.minimum(y,NY-1-y)<2*nominal).any():
        raise ValueError('latitude clipping')
    return nominal,y,x


def decode(name,path=PATH):
    """Return a boolean array for S (subtraction) or I (inpainting)."""
    if name not in ('S','I'):
        raise ValueError('expected S or I')
    nominal,y,x=unpack(np.load(path,allow_pickle=False))
    out=np.zeros((NY,NX),bool)
    for arcmin in ([3] if name=='S' else [6,10]):
        n=2*arcmin
        rho=.99*n*STEP
        dy=np.arange(-n,n+1)[None,:,None]
        dx=np.arange(-3*n,3*n+1)[None,None,:]
        chord=2.*np.sin(rho/2.)
        c,s=np.cos(dx*STEP),np.sin(dx*STEP)
        where=np.flatnonzero(nominal==arcmin)
        for start in range(0,len(where),768):
            k=where[start:start+768]
            cy=y[k,None,None]
            dec=(cy-7560)*STEP
            lat=dec+dy*STEP
            # Rotate the center to longitude zero. Compare three-dimensional
            # chord lengths to the strict cap boundary.
            cs=np.cos(lat)
            sq=(cs*c-np.cos(dec))**2+(cs*s)**2+(np.sin(lat)-np.sin(dec))**2
            i,j,h=np.nonzero(sq<chord**2)
            out[y[k[i]]+j-n,(x[k[i]]+h-3*n)%NX]=True
    return out
