"""Z140. A disjoint prediction set for the paired-window map difference."""
import ctypes as ct
from contextlib import ExitStack
from functools import lru_cache
from pathlib import Path

import numpy as np

from . import tail_window_sums as a, tail_transfer_bands as b
from .compact import signature

s, cl, im, tc = a.s, a.cl, a.im, a.tc
CPP = Path(__file__).with_name('tail_bands_pixels.cpp')
BASE = a.BASE.with_name('transfer.npz')
FIELDS = a.A21 + a.BROAD + [k+'_'+u for u in b.BANDS for k in im.MAPS]
SAMPLES = ['paired', 'outside', 'separated', 'cells', 'full']
RADIO = ['all', 'veto']
VETO = 126.
MINIMUM = 30.


@lru_cache(maxsize=1)
def evaluator():
    f = a.sb.compile_local(CPP.stem).tail_bands_pixels
    u8 = np.ctypeslib.ndpointer(dtype=np.uint8, flags='C_CONTIGUOUS')
    f.argtypes = [ct.c_int]*5+[a.sb.F64]*2+[u8]*4+[a.sb.F64]
    f.restype = ct.c_int
    return f


def evaluate(xyz, kernels, maps, threads=4):
    p = np.ascontiguousarray(xyz, dtype=float)
    if (p.shape != (len(p), 3) or not 0 < len(p) < 5000000 or not np.isfinite(p).all()
            or len(kernels) != 2 or len(maps) != 4):
        raise ValueError('native input')
    ny, nx = maps[0].shape
    if any(u.shape != (ny, nx) or u.dtype != np.dtype('>f4') or not u.flags.c_contiguous for u in maps):
        raise ValueError('FITS planes')
    if any(b.hermite_bound(k) > 1.e-8 for k in kernels):
        raise ValueError('interpolation')
    table = np.ascontiguousarray(np.column_stack([b.interpolation(k) for k in kernels]), dtype=float)
    if table.shape != (b.STEPS+1, 4) or not np.isfinite(table).all():
        raise ValueError('kernel')
    out = np.empty((len(p), 9))
    rc = evaluator()(len(p), ny, nx, b.STEPS, threads, p, table, *(m.view(np.uint8) for m in maps), out)
    if rc or not np.isfinite(out).all():
        raise ArithmeticError(('band evaluator', rc))
    out[:, :8] *= np.tile(im.SCALES, 2)
    return out


def pixels(ra, dec):
    kernels = list(b.windows().values())
    with ExitStack() as stack:
        masks, maps = im.images(stack)
        order = np.argsort(dec, kind='stable')
        p = a.science_xy(ra, dec)[order]
        raw = np.empty((len(p), 7))
        window = b.w.design()
        raw[order] = a.evaluate(p, window, maps, masks)
        checks = [a.reference(ra, dec, window, maps, masks, raw)]
        keep = raw[:, 5]==0.
        print('full clearance and brackets', len(p), keep.sum(), flush=True)
        other = np.zeros((len(p), 9))
        use = keep[order]
        other[order[use]] = evaluate(p[use], kernels, maps)
        np.testing.assert_array_equal(raw[keep, 4], other[keep, 8])
        for j, k in enumerate(kernels):
            probe = np.column_stack([other[keep, j*4:j*4+4], raw[keep, 4:]])
            checks.append(a.reference(ra[keep], dec[keep], k, maps, masks, probe))
    return keep, np.column_stack([raw[keep, :4], other[keep, :8]]), np.stack(checks)


def paired(ra, dec, act):
    keep = np.empty(len(ra), dtype=bool)
    ctr = np.empty_like(keep)
    for start in range(0, len(ra), s.BATCH):
        idx = slice(start, start+s.BATCH)
        ac = s.positions(ra[idx], dec[idx])[0]
        mask = s.maps.valid(act, ac).reshape(len(ra[idx]), -1)
        ctr[idx] = mask[:, 0]
        keep[idx] = s.p.r.weights(mask)[:, 0] > 0.
    return keep, ctr


def separation(ra, dec, paired, cell):
    if not paired.any() or paired.all():
        raise ValueError('no complement')
    tree = cl.Nearby(ra[paired], dec[paired])
    distance = tree.angles(ra, dec, MINIMUM)
    np.testing.assert_allclose(distance[paired], 0., atol=1.e-8)
    apart = distance > MINIMUM
    outside = ~np.isin(cell, cell[paired])
    if (apart[paired] | outside[paired]).any():
        raise ArithmeticError('selection overlap')
    return dict(paired=paired, outside=~paired, separated=apart, cells=outside, full=np.ones(len(ra),bool))


def radio(ra, dec):
    cat = s.c.p.z.p.raw()
    k = cl.Nearby(cat['ra'], cat['dec']).angles(ra, dec, VETO/60.)
    return k*60. > VETO


def totals(size, cell, cap, per, info, vals, use):
    i = np.flatnonzero(use)
    code = s.c.strata(cell[i], cap[i], {k: x[i] for k,x in info.items()})
    h = np.unique(code, return_inverse=True)[1]
    return tc.reduce(cell[i], size, h, info['weight_comp'][i], vals[i], per[i])

def verify(data):
    old = a.fetch()
    np.testing.assert_array_equal(data['blocks'], old['blocks'])
    np.testing.assert_array_equal(data['meta'][0,0], old['both_meta'][0])
    np.testing.assert_allclose(data['values'][0,0,...,:9], old['both'][0,...,:9], atol=1.e-9, rtol=0.)
    # The full sample has its own h means. Only unnormalized masses and raw sums add.
    for arrays in (data['meta'][..., [0,2,3]], data['values'][:,:,:,tc.TERMS.index('unit')]):
        np.testing.assert_allclose(arrays[0]+arrays[1], arrays[4], atol=1.e-8, rtol=1.e-11)
    counts = data['meta'][..., 0].sum(axis=2)
    np.testing.assert_array_equal(counts, data['flow'][..., 0])
    if not (counts[:,0] >= counts[:,1]).all():
        raise ArithmeticError('veto nesting')


def build():
    old = a.fetch()
    s.s.pr.check_inputs(s.c.o.OPTICAL+im.x.FILES+im.MAPS)
    blocks, cell, ra, dec, cap, per, info, disc = s.original()
    np.testing.assert_array_equal(blocks, old['blocks'])
    valid, center = paired(ra, dec, s.maps.release())
    if valid.sum() != old['edge'][1]:
        raise ArithmeticError('lensing selection')
    ok, mask_audit = a.mask15(ra, dec)
    np.testing.assert_array_equal(mask_audit, old['masks'])
    if valid[ok].sum() != old['edge'][2]:
        raise ArithmeticError('initial clearance')
    keep, angular, checks = pixels(ra[ok], dec[ok])
    i = np.flatnonzero(ok)[keep]
    ra, dec, cell = ra[i], dec[i], cell[i]
    cap, per = cap[i], per[i]
    info = {k: x[i] for k,x in info.items()}
    vals = np.column_stack([disc[i][:, [s.Y.index(k) for k in a.A21]], angular])
    if vals.shape != (len(i), len(FIELDS)) or not np.isfinite(vals).all():
        raise ArithmeticError('wrong sky output')
    scope = separation(ra, dec, valid[i], cell)
    center = center[i]
    veto = radio(ra, dec)
    groups = []
    for tag in SAMPLES:
        data = []
        for cut in RADIO:
            use = scope[tag].copy()
            if cut == 'veto':
                use &= veto
            sums, meta = totals(len(blocks), cell, cap, per, info, vals, use)
            flow = np.array([use.sum(), center[use].sum(), scope['separated'][use].sum(),
                             scope['cells'][use].sum(), (cap[use]==0).sum()])
            data.append((sums, meta, flow))
        groups.append(data)
    result = dict(blocks=blocks, audit=checks)
    for m, name in enumerate(['values', 'meta', 'flow']):
        result[name] = np.stack([[v[m] for v in g] for g in groups])
    verify(result)
    return result


def version():
    return signature(Path(__file__), CPP, a.version(), *[Path(mod.__file__) for mod in
           [a, b, s.c.p.z.p, s.c.p.z.p.rp]], FIELDS, RADIO, SAMPLES, VETO, MINIMUM)


def fetch(create=None):
    if not BASE.exists() and create is None:
        raise ValueError('run tail_transfer_sums')
    data = s.s.pr.cached(BASE, version(), create)
    verify(data)
    return data


def run(rebuild=False):
    d = fetch(build)
    if rebuild:
        other = build()
        for k, val in d.items():
            np.testing.assert_allclose(other[k], val, atol=1.e-9, rtol=0.)
        return
    rows, checks = [], []
    for j, sample in enumerate(SAMPLES):
        for k, cut in enumerate(RADIO):
            meta = d['meta'][j,k]
            v = d['values'][j,k]
            _, center, separated, cells, ngc = d['flow'][j,k]
            mass = v[:, tc.TERMS.index('direct'), 0]
            rows.append(dict(sample=sample, cut=cut, **dict(zip(tc.META, meta.sum(axis=0), strict=True)),
                        center=center, separated=separated, exclusive=cells, north=ngc,
                        blocks=(mass>0.).sum(), weight=mass.sum(), effective=mass.sum()**2/(mass@mass),
                        largest=mass.max()/mass.sum()))
    for j, name in enumerate(['broad', *b.BANDS]):
        for field,(num,err) in zip(im.MAPS+['pixels','failed','edge'], d['audit'][j], strict=True):
            checks.append(dict(window=name, field=field, n=num, error=err))
    b.write('support', rows)
    b.write('audit', checks)
    print(d['flow'][:,0], 'bytes', BASE.stat().st_size)


if __name__ == '__main__':
    import argparse
    parse = argparse.ArgumentParser(description=__doc__)
    parse.add_argument('--rebuild', action='store_true')
    run(parse.parse_args().rebuild)
