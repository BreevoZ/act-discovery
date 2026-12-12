"""Spherical offsets and interpolation. Map coordinates are always zero based."""
import numpy as np

ARCMIN = np.pi / 10800


def destination(ra, dec, radius, phi):
    """Great-circle offset from degrees by arcmin at angle phi (rad), west through north."""
    r, d = radius * ARCMIN, np.deg2rad(dec)
    sr, cr = np.sin(r), np.cos(r)
    sd, cd = np.sin(d), np.cos(d)
    north, east = sr * np.sin(phi), -sr * np.cos(phi)
    dr = np.arctan2(east, cd*cr - sd*north)
    d2 = np.arcsin(np.clip(sd*cr + cd*north, -1, 1))
    return (ra + np.rad2deg(dr)) % 360, np.rad2deg(d2)


def vector(ra, dec, ra2, dec2):
    """Azimuthal equidistant vector in arcmin. Real is west, imaginary north."""
    d, d2, da = np.deg2rad(dec), np.deg2rad(dec2), np.deg2rad(ra2-ra)
    w = -np.sin(da)*np.cos(d2)
    n = np.sin(d2)*np.cos(d) - np.cos(d2)*np.sin(d)*np.cos(da)
    z = np.sin(d)*np.sin(d2) + np.cos(d)*np.cos(d2)*np.cos(da)
    a = np.arctan2(np.hypot(w, n), z)
    return (w+1j*n) / (ARCMIN*np.sinc(a/np.pi))


def car_xy(header, ra, dec):
    """Native, equatorial full-longitude plate carrée projection of the ACT ILC products."""
    assert (header['CTYPE1'],header['CTYPE2']) == ('RA---CAR','DEC--CAR')
    assert header['CRVAL2'] == 0 and np.isclose(-header['CDELT1']*header['NAXIS1'],360.)
    x = (header['CRPIX1']-1 + (ra-header['CRVAL1'])/header['CDELT1']) % header['NAXIS1']
    return x, header['CRPIX2']-1 + dec/header['CDELT2']


def sample(im, x, y, *, cubic=False):
    """Bilinear or Keys cubic interpolation, periodic in RA only. Returns NaN outside DEC."""
    ny, nx = im.shape
    valid = (y >= 1 if cubic else y >= 0) & (y < ny-(2 if cubic else 1))
    j = np.floor(np.clip(y, 1 if cubic else 0, ny-(3 if cubic else 2))).astype(np.int64)
    i = np.floor(x).astype(np.int64)
    dx, dy = x-i, y-j
    if cubic:
        def weights(t):
            return (-.5*t*(1-t)**2, 1-2.5*t**2+1.5*t**3, .5*t+2*t**2-1.5*t**3, -.5*t**2*(1-t))
        wx, wy = weights(dx), weights(dy)
        result = sum(wrow*sum(wcol*im[j+row,(i+col)%nx] for col,wcol in enumerate(wx,-1))
                     for row,wrow in enumerate(wy,-1))
    else:
        i0, i1 = i%nx, (i+1)%nx
        result = ((1-dy)*((1-dx)*im[j,i0]+dx*im[j,i1])
                  +dy*((1-dx)*im[j+1,i0]+dx*im[j+1,i1]))
    return np.where(valid,result,np.nan)


def modes(values, maximum=4):
    """Discrete ring coefficients, with C0 the mean and C_m = 2 <y exp(i m phi)>."""
    coefs = np.fft.rfft(values, axis=-1)[...,:maximum+1].conj()/values.shape[-1]
    coefs[...,1:] *= 2
    return coefs
