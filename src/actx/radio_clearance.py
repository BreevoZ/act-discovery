"""Z130b. Reversible local controls and exact disk clearance for the ACT sky."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree
from . import geometry as geo, bearing_masks as bm, sky_basis as sb, periodic_caps as pc

CPP = Path(__file__).with_suffix('.cpp')


@lru_cache(maxsize=1)
def native():
    f = sb.compile_local('radio_clearance').radio_clearance
    def buf(dtype):
        return np.ctypeslib.ndpointer(dtype, flags='C_CONTIGUOUS')
    f.argtypes = [ct.c_int] * 3 + [buf(np.uint16), buf(np.int32), sb.F64,
                ct.c_double, ct.c_double, ct.c_int, buf(np.uint8)]
    f.restype = ct.c_int
    return f


class Mask:
    """Use the native WCS of each mask independently. No interpolation."""
    def __init__(self, hdr, prefix):
        self.hdr, self.prefix = hdr, prefix
        self.ny, self.nx = hdr['NAXIS2'], hdr['NAXIS1']
        if (prefix.shape != (self.ny, self.nx + 1) or self.nx % 8 or
            not np.isclose(hdr['CDELT1'], -hdr['CDELT2'], rtol=1.e-12, atol=0.)):
            raise ValueError('grid shape or pixel scale')
        self.tile = bm.shortcut(prefix, prefix)
        self.step = np.deg2rad(hdr['CDELT2'])

    def query(self, ra, dec, radius, threads=4):
        ra, dec = np.broadcast_arrays(ra, dec)
        if ra.ndim != 1 or not 0 < len(ra) < 2**30:
            raise ValueError('one vector required')
        x, y = geo.car_xy(self.hdr, ra, dec)
        xyz = np.ascontiguousarray(np.column_stack([x, y, np.deg2rad(dec)]), dtype=np.float64)
        out = np.empty(len(ra), np.uint8)
        rc = native()(len(out), self.ny, self.nx, self.prefix, self.tile, xyz, self.step,
                      float(radius) * geo.ARCMIN, threads, out)
        if rc or (out > 1).any():
            raise ArithmeticError(('disk query', rc))
        return out.astype(bool)

    def compare(self, ra, dec, radius, result):
        x, y = geo.car_xy(self.hdr, ra, dec)
        edge = radius / (60. * self.hdr['CDELT2'])
        close = np.minimum(abs(y - edge), abs(y - (self.ny - 1 - edge)))
        i = np.unique(np.r_[np.linspace(0, len(ra) - 1, min(len(ra), 191), dtype=int),
                      np.argsort(close)[:8], np.argsort(np.minimum(x, self.nx - x))[:8],
                      np.flatnonzero(~result)[:16]])
        exact = pc.caps(self.prefix, self.hdr, ra[i], dec[i], radius)
        np.testing.assert_array_equal(exact, result[i])
        return len(i)


def parallel(ra, dec, distance, sign):
    """Longitude shifts with fixed great-circle length. Each sign undoes the other."""
    if sign not in [-1, 1] or not 0. < distance < 180. or (abs(dec) >= 80.).any():
        raise ValueError('displacement')
    step = np.sin(.5 * distance * geo.ARCMIN) / np.cos(np.deg2rad(dec))
    return (ra + sign * np.rad2deg(2. * np.arcsin(step))) % 360., dec


@lru_cache(maxsize=1)
def pole():
    sky = SkyCoord(l=0., b=90., unit='deg', frame='galactic').icrs
    return sky.cartesian.xyz.value


def inside(ra, dec):
    """Fast equivalent to the original |Galactic latitude| and declination cuts."""
    unit = sb.xyz(ra, dec)
    mask = (dec >= -34.5) & (dec < 23.)
    return mask & (abs(unit @ pole()) > np.sin(np.deg2rad(20.)))


class Nearby:
    """Inclusive nearest-bin assignment. Compute the final angle from position pairs."""
    def __init__(self, ra, dec):
        self.ra, self.dec = np.asarray(ra), np.asarray(dec)
        self.tree = cKDTree(sb.xyz(self.ra, self.dec))

    def angles(self, ra, dec, radius):
        cutoff = 2. * np.sin(.5 * radius * geo.ARCMIN) + 1.e-12
        v, j = self.tree.query(sb.xyz(ra, dec), workers=3, distance_upper_bound=cutoff)
        use = np.isfinite(v)
        result = np.full(len(ra), np.inf)
        result[use] = abs(geo.vector(ra[use], dec[use], self.ra[j[use]], self.dec[j[use]]))
        np.testing.assert_allclose(result[use], 2. * np.arcsin(.5 * v[use]) / geo.ARCMIN,
                                   atol=1.e-8, rtol=0.)
        return result
