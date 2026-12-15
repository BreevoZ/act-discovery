"""Z138. Native compact aperture on the Z136 lensing-paired sample."""
import ctypes as ct
from contextlib import ExitStack
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as units
from astropy.coordinates import angular_separation
from astropy.io import fits
from astropy.wcs import WCS
from numpy.polynomial import chebyshev as ch

from . import tail_shape_sums as s, tail_window as w, radio_clearance as cl
from .compact import signature, write_csv

im, sb, tc = s.v.p.d.im, cl.sb, s.tc
CPP = Path(__file__).with_name('tail_window_pixels.cpp')
BASE = s.BASE.with_name('concentrated.npz')
A21 = [k+'_21' for k in im.MAPS]
BROAD = [k+'_broad' for k in im.MAPS]
LOW = [k+'_low' for k in s.maps.KEYS]
FIELDS = A21 + BROAD + LOW
TAGS = ['both', 'mask15']


def write(name, rows):
    write_csv(w.ROOT/'results'/('tail_window_'+name+'.csv'), pd.DataFrame(rows))


@lru_cache(maxsize=1)
def evaluator():
    f = sb.compile_local(CPP.stem).tail_window_pixels
    u8 = np.ctypeslib.ndpointer(dtype=np.uint8, flags='C_CONTIGUOUS')
    f.argtypes = [ct.c_int]*3 + [sb.F64]*2 + [u8]*7 + [ct.c_int, sb.F64]
    f.restype = ct.c_int
    return f


def clenshaw(window):
    if len(window.coeff) != 17:
        raise ValueError('fixed polynomial length')
    c = ch.chebinterpolate(lambda t: window(.5*(1.-t)), 16)
    z = np.linspace(-1., 1., 257)
    np.testing.assert_allclose(ch.chebval(z, c), window(.5*(1.-z)), atol=6.e-13, rtol=0.)
    return np.ascontiguousarray(c)


def evaluate(positions, window, maps, masks, threads=4):
    """Check all shapes before using C pointers. Pos columns x, y and latitude (radians)."""
    xyz = np.ascontiguousarray(positions, dtype=float)
    if xyz.shape != (len(xyz), 3) or not 1 <= len(xyz) <= 5000000 or not np.isfinite(xyz).all():
        raise ValueError('coordinates')
    if len(maps) != 4 or len(masks) != 3:
        raise ValueError('planes')
    ny, nx = maps[0].shape
    ptr = []
    for k, a in enumerate([*maps, *masks]):
        if a.shape != (ny, nx) or a.dtype != np.dtype('>f4' if k < 5 else 'u1') or not a.flags.c_contiguous:
            raise ValueError('map encoding')
        ptr.append(a.view(np.uint8))
    out = np.empty((len(xyz), 7))
    rc = evaluator()(len(xyz), ny, nx, xyz, clenshaw(window), *ptr, threads, out)
    if rc or not np.isfinite(out).all():
        raise ArithmeticError(('native moment', rc))
    out[:, :4] *= im.SCALES
    return out


def science_xy(ra, dec):
    return np.stack([(21600.-120.*ra) % im.NX, 7559.5+120.*dec, np.deg2rad(dec)], axis=1)


def mask15(ra, dec):
    both = np.ones(len(ra), bool)
    audit = []
    for name in im.x.KEYS:
        test = cl.Mask(*s.c.o.vd.grid(name))
        ok = test.query(ra, dec, w.RADIUS)
        count = test.compare(ra, dec, w.RADIUS, ok)
        both &= ok
        audit.append([ok.sum(), count])
        del test
    return both, np.asarray(audit)

def reference(ra, dec, window, maps, masks, result):
    """Independent WCS, great-circle distances, Legendre basis and direct pixel sums."""
    frame = WCS(fits.getheader(im.x.raw(im.MAPS[0])))
    x, y = frame.all_world2pix(ra, dec, 0)
    i = np.unique(np.r_[np.random.default_rng(173819).choice(len(ra), min(307, len(ra)), replace=False),
         np.argsort(np.minimum(x%im.NX, -x%im.NX))[:18], np.argsort(dec)[:15], np.argsort(dec)[-15:],
         np.flatnonzero(result[:, 5] > 0.)[:20], result[:, 6].argmax()])
    dy, dx = np.mgrid[-33:34, -44:45]
    out = []
    for j in i:
        col = (int(np.rint(x[j]))+dx.ravel())%im.NX
        row = int(np.rint(y[j]))+dy.ravel()
        lon, lat = frame.all_pix2world(col, row, 0)
        r = angular_separation(ra[j]*units.deg, dec[j]*units.deg, lon*units.deg, lat*units.deg).to_value(units.rad)
        use = r <= w.RADIUS*w.ARCMIN
        rad = np.sin(.5*r[use])**2/w.FRACTION
        col, row = col[use], row[use]
        safe, ok = im.masks_at(masks, col, row)
        if not safe.all() and not np.all((masks[0][row, col] > .99) & (masks[0][row+1, col] > .99)):
            raise ArithmeticError('footprint')
        area = np.cos(np.deg2rad(lat[use]))
        weight = w.native(window, rad, area)
        raw = abs(window(rad))*area
        a = [(weight @ f[row, col].astype(float))*u for f, u in zip(maps, im.SCALES, strict=True)]
        out.append([*a, len(row), (~ok).sum(), raw[~ok].sum()/raw.sum()])
    np.testing.assert_allclose(result[i], out, atol=4.e-8, rtol=0.)
    return np.column_stack([np.full(result.shape[1], len(i)), np.max(abs(result[i]-out), axis=0)])


def sky_pixels(ra, dec, window):
    with ExitStack() as stack:
        masks, maps = im.images(stack)
        order = np.argsort(dec, kind='stable')
        coords = science_xy(ra, dec)
        y = np.empty((len(ra), 7))
        y[order] = evaluate(coords[order], window, maps, masks)
        audit = reference(ra, dec, window, maps, masks, y)
    return y, audit


def lens(ra, dec, act):
    a = np.zeros((len(ra), len(LOW)))
    valid = np.zeros(len(ra), bool)
    entries = []
    for start in range(0, len(ra), s.BATCH):
        sl = slice(start, start+s.BATCH)
        ac = s.positions(ra[sl], dec[sl])[0]
        weights = s.p.r.weights(s.maps.valid(act, ac).reshape(len(ra[sl]), -1))
        valid[sl] = weights[:, 0] > 0.
        idx = np.flatnonzero(weights)
        if not len(idx):
            continue
        loc = ac[idx]
        for k, name in enumerate(s.maps.KEYS):
            values = s.maps.field(act, name, 'low', loc, epsilon=1.e-10)
            if len(entries) == k:
                ell, raw = act[name, 'alm']
                taper = s.maps.L.taper('low')
                keep = ell < len(taper)
                s.audit(loc, (raw[keep]*taper[ell[keep]], len(taper)-1), values, entries, k)
            buf = np.zeros_like(weights)
            buf.flat[idx] = values
            a[sl, k] = s.p.r.pair(weights, buf)
    if len(entries) != len(LOW):
        raise ArithmeticError('missing synthesis audits')
    return valid, a, np.asarray(entries)


def build():
    old = s.fetch()
    s.s.pr.check_inputs(s.c.o.OPTICAL + im.x.FILES + im.MAPS)
    blocks, cell, ra, dec, cap, per, info, fields = s.original()
    np.testing.assert_array_equal(blocks, old['blocks'])
    d = dict(blocks=blocks)
    clear, d['masks'] = mask15(ra, dec)
    print('sites, clear', len(ra), clear.sum(), flush=True)
    valid, lensing, d['harmonics'] = lens(ra, dec, s.maps.release())
    disk = fields[:, [s.Y.index(k) for k in A21]]
    early, meta = s.reduce(blocks, cell, cap, per, info, valid, np.column_stack([disk, lensing]))
    np.testing.assert_array_equal(meta, old['act_meta'])
    sel = [0]+[1+s.A_NAMES.index(k) for k in A21+LOW]
    np.testing.assert_allclose(early, old['act'][..., sel], atol=1.e-8, rtol=0.)
    clear &= valid
    print('ACT and clear', valid.sum(), clear.sum(), flush=True)
    pixels, d['audit'] = sky_pixels(ra[clear], dec[clear], w.design())
    ok = pixels[:, 5] == 0
    d['edge'] = np.array([len(ra), valid.sum(), len(ok), ok.sum(),
             pixels[:, 4].min(), pixels[:, 4].max(), pixels[:, 5].max(),
             pixels[:, 6].mean(), pixels[:, 6].max()])
    values = np.column_stack([disk[clear], pixels[:, :4], lensing[clear]])
    data = {k: x[clear] for k, x in info.items()}
    for tag, use in zip(TAGS, [ok, np.ones(len(ok), bool)], strict=True):
        x, diag = s.reduce(blocks, cell[clear], cap[clear], per[clear], data, use, values)
        x[..., -len(LOW):] = np.round(x[..., -len(LOW):], decimals=8)
        d[tag], d[tag+'_meta'] = x, diag
    return d


def version():
    return signature(Path(__file__), CPP, s.version(), cl.CPP, *[Path(x.__file__) for x in
                [s, w, cl, cl.sb, cl.bm, cl.pc, im, im.x, s.c.o.vd, s.p.r]], FIELDS, TAGS)


def fetch(create=None):
    if not BASE.exists() and create is None:
        raise ValueError('run tail_window_sums')
    data = s.s.pr.cached(BASE, version(), create)
    for j, tag in enumerate(TAGS):
        if data[tag+'_meta'][0, :, 0].sum() != data['edge'][3-j]:
            raise ArithmeticError('retention')
        y = data[tag][..., tc.TERMS.index('curve'), :]
        np.testing.assert_allclose(y[:, :, 1:],
            (data[tag][..., tc.TERMS.index('d32'), 1:] - data[tag][..., tc.TERMS.index('d21'), 1:]), atol=3.e-8)
    return data


def run(rebuild=False):
    data = fetch(build)
    if rebuild:
        new = build()
        for name, a in data.items():
            np.testing.assert_allclose(new[name], a, atol=1.1e-8, rtol=0.)
        return
    names = ['original', 'paired', 'clear15', 'bracketed', 'minpix', 'maxpix', 'maxfail', 'mean_edge', 'max_edge']
    record = dict(zip(names, data['edge'], strict=True))
    for name, (n, check) in zip(im.x.KEYS, data['masks'], strict=True):
        record[name] = n
        record['checks_'+name] = check
    write('retention', [record])
    rows = []
    for tag in TAGS:
        for k, cut in enumerate(s.CUTS):
            diag = data[tag+'_meta'][k]
            q = data[tag][k, :, tc.TERMS.index('curve'), 0]
            rows.append(dict(tag=tag, cut=cut, **dict(zip(tc.META, diag.sum(axis=0), strict=True)),
                        cells=(q>0.).sum(), mass=q.sum(), effective=q.sum()**2/(q@q)))
    write('support', rows)
    labels = BROAD+['pixels', 'failed', 'leak']
    audit = [dict(field=k, n=n, error=v) for k, (n,v) in zip(labels, data['audit'], strict=True)]
    audit += [dict(field=LOW[int(j)], n=n, error=v) for j,n,v in data['harmonics']]
    write('audit', audit)
    print(record, 'bytes', BASE.stat().st_size)


if __name__ == '__main__':
    import argparse
    parse = argparse.ArgumentParser(description=__doc__)
    parse.add_argument('--rebuild', action='store_true')
    run(parse.parse_args().rebuild)
