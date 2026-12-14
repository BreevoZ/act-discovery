"""Z126. Nearest NVSS bins inside the old 72 arcsec cut, with independent audits."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import radio_symmetric_sums as s
from .compact import signature, write_csv

z, b, d, audit = s.z, s.b, s.d, s.m.audit
EDGES = np.array([5, 10, 15, 20, 30, 45, 60, 72])
CENTRAL = list(EDGES).index(10)


def write(name, rows):
    write_csv(s.m.ROOT / 'results' / ('radio_central_' + name + '.csv'), pd.DataFrame(rows))


def nearest(ra, dec, cat, tree):
    """One component per sightline, preserving exact great-circle binning."""
    bound = 2. * np.sin(73. / 120. * d.im.ARCMIN)
    dist, row = tree.query(z.o.rb.xyz(ra, dec), distance_upper_bound=bound, workers=3)
    i = np.flatnonzero(np.isfinite(dist))
    j = row[i]
    radius = np.full(len(ra), np.inf)
    radius[i] = 60. * abs(z.o.geo.vector(ra[i], dec[i], cat['ra'][j], cat['dec'][j]))
    np.testing.assert_allclose(radius[i], 120. * np.arcsin(.5 * dist[i]) / d.im.ARCMIN,
                               rtol=0., atol=1.e-7)
    return radius, row


def check(ra, dec, cat, radius):
    """Check every boundary from both sides plus regularly spaced positions."""
    test = list(np.linspace(0, len(ra) - 1, 32, dtype=int))
    for edge in EDGES:
        for cond in (radius <= edge, (radius > edge) & np.isfinite(radius)):
            k = np.flatnonzero(cond)
            if len(k):
                test.append(k[np.argmin(abs(radius[k] - edge))])
    i = np.unique(test)
    hits = audit.p.scan(ra[i], dec[i], cat['ra'], cat['dec'], 73. / 60.)
    truth = np.array([60. * min(r, default=np.inf) for j, r in hits])
    np.testing.assert_array_equal(np.searchsorted(EDGES, radius[i]), np.searchsorted(EDGES, truth))
    use = truth <= EDGES[-1]
    np.testing.assert_allclose(radius[i[use]], truth[use], atol=1.e-7, rtol=0.)
    return len(i), use.sum(), abs(radius[i[use]] - truth[use]).max(initial=0.)


def grouped(code, bins, field):
    """Compensated aperture sums in nonoverlapping intervals ending at each edge."""
    n = len(code)
    if (len(bins) != n or field.shape != (n, 4, 3, 2) or np.any(bins < 0) or
            np.any(bins >= len(EDGES)) or not np.isfinite(field).all()):
        raise ValueError('near fields')
    keys, k = np.unique(code, return_inverse=True)
    diff = (field[..., 0] - field[..., 1]).transpose(0, 2, 1)
    rows = np.column_stack([np.ones(n), diff.reshape(n, 12)])
    out = np.zeros((len(keys), len(EDGES), s.TERMS))
    np.add.at(out, (k, bins), rows)
    return keys, out


def validate(oldkey, old, keys, out):
    """Subtract the stored survivors from all positions, including no-hit groups."""
    expected = old[:, 0, 0] - old[:, 0, 1]
    observed = np.zeros_like(expected)
    i = np.searchsorted(oldkey, keys)
    np.testing.assert_array_equal(oldkey[i], keys)
    observed[i] = out.sum(axis=1)
    np.testing.assert_array_equal(observed[:, 0], expected[:, 0])
    np.testing.assert_allclose(observed, expected, atol=1.e-7, rtol=1.e-10)
    return abs(observed - expected).max()


def sample(ra, dec, masks, maps, workers):
    value = np.empty((len(ra), 4, 3, 2))

    def fill(start):
        k = slice(start, start + 2048)
        value[k] = d.sample(ra[k], dec[k], masks, maps)

    list(workers.map(fill, range(0, len(ra), 2048)))
    return value


def build(t, clusters, cat, tree, masks, maps, workers):
    ra, dec = t['ra'], t['dec']
    radius, _ = nearest(ra, dec, cat, tree)
    counts = check(ra, dec, cat, radius)
    keep = radius <= EDGES[-1]
    a, u = ra[keep], dec[keep]
    code, cluster_checks = s.index(a, u, t['group'][keep] // 2, clusters)
    value = sample(a, u, masks, maps, workers)
    j = np.unique(np.r_[np.linspace(0, len(a) - 1, 24, dtype=int),
                        [np.argmin(abs(radius[keep] - r)) for r in EDGES]])
    direct = audit.w.pixels(a[j], u[j], masks, maps)
    np.testing.assert_allclose(direct, value[j], atol=1.e-8, rtol=0.)
    keys, by = grouped(code, np.searchsorted(EDGES, radius[keep]), value)
    return dict(group=keys, sums=by, audit=np.r_[counts, cluster_checks, len(j),
                                                 abs(direct - value[j]).max()])


def galaxies():
    """Existing galaxy hits use ceil(milliarcseconds) to one arcmin, then a sentinel."""
    q, env, field, hits = s.g.inputs()
    west, xray, act, _ = s.c.proximity(q, env)
    code = s.pack(2 * s.rs.sky_blocks(q.ra.values, q.dec.values) + q.deep.values,
                  west, act.sep, xray.sep)
    bits = hits['mask'][:, 0]
    old = s.grouped(code, bits, field)
    use = z.design(bits, 0)[0]
    near = env['nvss'][:, 0]
    if np.any((near <= 60000) & ~use):
        raise ArithmeticError('nested cuts')
    # 65535 is outside the last fine cut. The mask distinguishes the final interval.
    bins = np.searchsorted(EDGES[:-1] * 1000, near[use])
    subset = grouped(code[use], bins, field[use])
    error = validate(*old, *subset)
    close = env['central_flux'] > 0.
    if np.any(close & (near > 10000)):
        raise ArithmeticError('galaxy association')
    linked = grouped(code[close], np.full(close.sum(), CENTRAL), field[close])
    return old, subset, linked, error


def parts():
    for item in s.parts():
        yield item, item[-1].with_name('core_' + item[-1].name)


def fetch(item, path, create=None):
    if not path.exists() and create is None:
        raise ValueError('run radio_central_sums')
    key = signature(Path(__file__), Path(s.__file__), Path(audit.p.__file__),
                    Path(audit.w.__file__), z.key(item[0], item[1][0]), item[-1], EDGES)
    saved = b.pr.cached(path, key, create)
    if saved['sums'].shape != (len(saved['group']), len(EDGES), s.TERMS):
        raise ValueError('summary shape')
    old = s.fetch(*item)
    error = validate(old['group'], old['sums'], saved['group'], saved['sums'])
    return saved, error


def combined():
    return z.merge([fetch(*part)[0] for part in parts()])


def run(rebuild=False):
    todo = list(parts())
    rows = []
    with ExitStack() as stack:
        if rebuild or any(not path.exists() for _, path in todo):
            b.pr.check_inputs(b.CAPS + b.LAYERS + d.MAPS)
            clusters = s.c.clusters()
            cat = z.p.raw()
            tree = cKDTree(z.o.rb.xyz(cat['ra'], cat['dec']))
            masks, maps = d.im.images(stack)
            workers = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        table = last = None
        for item, path in todo:
            name, spec, old = item
            if (rebuild or not path.exists()) and name != last:
                table = None
                table = z.position(name)
                last = name
            start, k = spec[:2]

            def create():
                t = {key: v[k] for key, v in table.items()}
                return build(t, clusters, cat, tree, masks, maps, workers)

            saved, error = fetch(item, path, create)
            if rebuild:
                fresh = create()
                for key in saved:
                    np.testing.assert_array_equal(saved[key], fresh[key])
            nr, nh, er, nx, ex, na, ea, npix, epix = saved['audit']
            rows.append(dict(cap=name, start=start, stop=k.stop, groups=len(saved['group']),
                             hits=saved['sums'][..., 0].sum(), bytes=path.stat().st_size,
                             checked=nr, matched=nh, arcsec=er, nx=nx, ex=ex, na=na, ea=ea,
                             pixels=npix, pixel_error=epix, agreement=error,
                             digest=signature(*saved.values())))
            print(name, k.stop, rows[-1]['hits'], error, flush=True)
    if not rebuild:
        write('audit', rows)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild', action='store_true')
    run(parser.parse_args().rebuild)
