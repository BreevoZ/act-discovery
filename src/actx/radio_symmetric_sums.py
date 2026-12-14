"""Z121. ACT and eRASS1 proximity strata on both sides of the DESI comparison."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

from astropy.coordinates import SkyCoord, angular_separation
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree

from . import radio_scales_sums as m, radio_cluster as c
from .compact import signature, write_csv

b, d, z, r, g, rs = m.b, m.d, m.z, m.r, m.r.g, m.r.rs
BANDS = np.array([2.1, 5., 10., 15., 20.])
N = len(BANDS) + 1
TERMS = 1 + 3 * len(d.MAPS)


def write(name, rows):
    write_csv(m.ROOT / 'results' / ('radio_symmetric_' + name + '.csv'), pd.DataFrame(rows))


def pack(group, west, act, xray):
    """Keys preserve the geographical cell and the original depth class."""
    return (4 * group + 2 * west.astype(int) + (xray <= 10.)) * N + np.searchsorted(BANDS, act)


def unpack(code):
    tag, band = np.divmod(code, N)
    return tag // 4, (tag % 4) >= 2, band, tag % 2 == 1


def distance(ra, dec, cl):
    target = c.Catalog(ra, dec, np.zeros(len(ra)))
    nearest = c.nearest(target, cl)
    # Direct spherical search among every possible center for up to 23 positions per batch.
    i = np.unique(np.r_[np.linspace(0, len(ra) - 1, 17, dtype=int),
                        np.argmin(nearest.sep), [np.argmin(abs(nearest.sep - rad)) for rad in BANDS]])
    true = np.rad2deg(angular_separation(*[np.deg2rad(v) for v in
                         (ra[i, None], dec[i, None], cl.ra[None], cl.dec[None])])).min(axis=1) * 60.
    error = abs(nearest.sep[i] - true)
    if np.max(error) > 1.e-8:
        raise ArithmeticError('cluster registration')
    np.testing.assert_array_equal(np.searchsorted(BANDS, nearest.sep[i]), np.searchsorted(BANDS, true))
    return nearest.sep, error


def index(ra, dec, group, clusters):
    west = SkyCoord(ra, dec, unit='deg').galactic.l.deg > 180.
    xray, dx = distance(ra, dec, clusters[0])
    act, da = distance(ra, dec, clusters[1])
    code = pack(group, west, act, xray)
    return code, np.r_[len(dx), dx.max(), len(da), da.max()]


def grouped(code, bits, value):
    """Output group, veto radius, veto geometry, count and 12 profile sums."""
    keys, j = np.unique(code, return_inverse=True)
    n = len(j)
    mat = csr_matrix((np.ones(n), (j, np.arange(n))), shape=(len(keys), n))
    field = (value[..., 0] - value[..., 1]).transpose(0, 2, 1)
    full = np.column_stack([np.ones(n), field.reshape(n, -1)])
    if full.shape != (n, TERMS) or not np.isfinite(full).all():
        raise ValueError('nonfinite input')
    out = np.empty((len(keys), 3, 4, TERMS))
    out[:, :, 0] = (mat @ full)[:, None]
    for v in range(3):
        disk, ann = z.design(bits, v)
        for i, reject in enumerate((disk, ann, disk | ann), 1):
            out[:, v, i] = mat @ (full * ~reject[:, None])
    return keys, out


def reference(old):
    cells, t = r.combine(old['group'] // 2, old['sums'][:, :, :, 0])
    count = t[:, 0, :, :, 0:1]
    field = (t[..., 1::2] - t[..., 2::2]).transpose(0, 2, 3, 1, 4)
    return cells, np.concatenate([count, field.reshape(len(cells), 3, 4, -1)], axis=-1)


def compare(cells, out, old):
    a, expected = reference(old)
    k, got = r.combine(unpack(cells)[0], out)
    np.testing.assert_array_equal(k, a)
    np.testing.assert_array_equal(got[..., 0], expected[..., 0])
    np.testing.assert_allclose(got, expected, atol=1.e-7, rtol=1.e-10)
    return np.max(abs(got - expected))


def build(t, clusters, cat, tree, masks, maps, workers):
    ra, dec = t['ra'], t['dec']
    code, audit = index(ra, dec, t['group'] // 2, clusters)
    bits = z.radio(ra, dec, cat, tree)
    value = np.empty((len(ra), 4, 3, 2))

    def fill(start):
        k = slice(start, start + 2048)
        value[k] = d.sample(ra[k], dec[k], masks, maps)

    list(workers.map(fill, range(0, len(ra), 2048)))
    cells, out = grouped(code, bits, value)
    return dict(group=cells, sums=out, audit=audit)


def parts():
    for name in b.CAPS:
        for spec in m.pieces(name):
            path = spec[-1]
            yield name, spec, path.with_name('near_' + path.name)


def fetch(name, spec, path, create=None):
    if not path.exists() and create is None:
        raise ValueError('run radio_symmetric_sums')
    key = signature(Path(__file__), Path(c.__file__), Path(z.__file__),
                    Path(m.__file__), z.key(name, spec[0]), *spec[2:])
    x = b.pr.cached(path, key, create)
    if x['sums'].shape != (len(x['group']), 3, 4, TERMS):
        raise ValueError('unexpected summary')
    return x


def combined():
    return z.merge([fetch(*item) for item in parts()])


def galaxies():
    q, env, field, hits = g.inputs()
    west, xray, act, _ = c.proximity(q, env)
    code = pack(2 * rs.sky_blocks(q.ra.values, q.dec.values) + q.deep.values, west, act.sep, xray.sep)
    return grouped(code, hits['mask'][:, 0], field)


def run(rebuild=False):
    todo = list(parts())
    access = rebuild or any(not path.exists() for _, _, path in todo)
    rows = []
    with ExitStack() as stack:
        if access:
            b.pr.check_inputs(b.CAPS + b.LAYERS + d.MAPS)
            clusters = c.clusters()
            cat = z.p.raw()
            tree = cKDTree(z.o.rb.xyz(cat['ra'], cat['dec']))
            masks, maps = d.im.images(stack)
            workers = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        last = None
        table = None
        for name, spec, path in todo:
            if (rebuild or not path.exists()) and name != last:
                table = None
                table = z.position(name)
                last = name
            start, k = spec[:2]

            def create():
                return build({key: a[k] for key, a in table.items()}, clusters, cat, tree, masks, maps, workers)

            saved = fetch(name, spec, path, create)
            if rebuild:
                fresh = create()
                for key in saved:
                    np.testing.assert_array_equal(saved[key], fresh[key])
            err = compare(saved['group'], saved['sums'], m.read(name, spec))
            nx, ex, na, ea = saved['audit']
            rows.append(dict(cap=name, start=start, stop=k.stop, groups=len(saved['group']),
                             bytes=path.stat().st_size, nx=int(nx), ex=ex, na=int(na), ea=ea,
                             agreement=err, digest=signature(*saved.values())))
            print(name, k.stop, err, path.stat().st_size, flush=True)
    if not rebuild:
        write('audit', rows)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild', action='store_true')
    run(parser.parse_args().rebuild)
