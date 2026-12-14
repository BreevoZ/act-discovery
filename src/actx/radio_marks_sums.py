"""Z128. Group the radio neighbours of the two populations by observed properties."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import radio_transport as t
from .compact import signature, write_csv

s, a = t.s, t.a
z, d, b = s.z, s.d, s.b
# Additional within-bin splits and the reported major-axis limit permit secondary checks.
EDGES = np.array([2.5, 5., 7.5, 10., 15., 20., 30., 45., 60., 72., 90., 108., 126., 144.])
FLUX = np.array([5., 10., 20., 50.])
GROUP = (len(EDGES), len(FLUX) + 1, 2, 2)
RADIX = int(np.prod(GROUP))
ARCHIVE = b.BASE / 'marks_lrg.npz'


def write(key, rows):
    write_csv(s.m.ROOT / 'results' / ('radio_marks_' + key + '.csv'), pd.DataFrame(rows))


def radio(ra, dec, cat, tree):
    """Nearest component, full multiplicity to sqrt(2) x 144 arcsec. Ties by catalogue order."""
    num = np.zeros(len(ra), int)
    sep = np.full(len(ra), np.inf)
    closest = np.full(len(ra), -1)
    for start in range(0, len(ra), 32768):
        k = slice(start, start + 32768)
        i, j, r = z.p.candidates(ra[k], dec[k], tree, cat)
        ordered = np.lexsort((j, r, i))
        _, first, counts = np.unique(i[ordered], return_index=True, return_counts=True)
        take = ordered[first]
        index = start + i[take]
        num[index] = counts
        sep[index] = 60. * r[take]
        closest[index] = j[take]
    return sep, closest, num


def marks(labels, radius, flux, multiple, limit):
    if (np.any(radius < 0.) or np.any(radius > EDGES[-1]) or np.any(flux <= 0.) or
            not np.isfinite(radius + flux).all() or not np.all(np.isin(limit, [0, 1]))):
        raise ValueError('invalid mark')
    idx = (np.searchsorted(EDGES, radius), np.searchsorted(FLUX, flux, side='right'),
           multiple.astype(int), limit.astype(int))
    return RADIX * labels + np.ravel_multi_index(idx, GROUP)


def decode(keys):
    group, rem = np.divmod(keys, RADIX)
    return (group, *np.unravel_index(rem, GROUP))


def reduce(code, field):
    # Store the two observables in each of the four maps, including counts, once.
    val = field[..., 0] - field[..., 1]
    x = np.stack([val[..., 2] - val[..., 0], val[..., 1]], axis=1)
    if x.shape != (len(code), 2, 4) or not np.isfinite(x).all():
        raise ValueError('microwave data')
    return s.r.combine(code, np.column_stack([np.ones(len(code)), x.reshape(-1, 8)]))


def inspect(ra, dec, cat, data):
    radius, closest, num = data
    hit = np.flatnonzero(radius <= EDGES[-1])
    positions = [np.linspace(0, len(ra) - 1, 24, dtype=int),
                 hit[np.linspace(0, len(hit) - 1, 24, dtype=int)]]
    for mask in (num[hit] > 1, cat['compact'][closest[hit]] == 0., cat['flux'][closest[hit]] >= 50.):
        where = hit[mask]
        if len(where):
            positions.append(where[np.linspace(0, len(where) - 1, 16, dtype=int)])
    for edge in EDGES:
        for keep in [radius <= edge, (radius > edge) & np.isfinite(radius)]:
            idx = np.flatnonzero(keep)
            if len(idx):
                positions.append([idx[np.argmin(abs(radius[idx] - edge))]])
    for edge in FLUX:
        f = cat['flux'][closest[hit]]
        for keep in [f < edge, f >= edge]:
            idx = np.flatnonzero(keep)
            if len(idx):
                positions.append([hit[idx[np.argmin(abs(f[idx] - edge))]]])
    pos = np.unique(np.concatenate(positions))
    direct = a.audit.p.scan(ra[pos], dec[pos], cat['ra'], cat['dec'], d.EDGE[-1])
    err = 0.
    for i, (rows, sep) in zip(pos, direct, strict=True):
        if num[i] != len(rows):
            raise ValueError('multiplicity')
        if len(rows):
            j = min(zip(sep, rows, strict=True))
            if j[1] != closest[i]:
                raise ValueError('nearest component')
            err = max(err, abs(j[0] * 60. - radius[i]))
            if np.searchsorted(EDGES, j[0] * 60.) != np.searchsorted(EDGES, radius[i]):
                raise ValueError('separation bin')
    if err > 1.e-7:
        raise ArithmeticError('nearest distance')
    return np.r_[len(pos), (num[pos] > 1).sum(), err]


def one(ra, dec, levels, cat, tree, cluster, masks, maps, workers, original=None):
    result = radio(ra, dec, cat, tree)
    checks = inspect(ra, dec, cat, result)
    radius, closest, number = result
    i = np.flatnonzero(radius <= EDGES[-1])
    sep, audit = s.distance(ra[i], dec[i], cluster)
    if original is not None:
        meta, field, hits = original
        np.testing.assert_array_equal(np.ceil(sep * 60000.), meta['cluster_mas'][i])
        np.testing.assert_array_equal(np.flatnonzero(z.design(hits['mask'][:, 0], 2)[0]), i)
        np.testing.assert_array_equal(hits['number'].sum(axis=1), number)
        fine = radius <= 60.
        np.testing.assert_array_equal(np.ceil(radius[fine] * 1000.), meta['nvss'][fine, 0])
    i = i[sep > 10.]
    nearest = closest[i]
    tag = marks(levels[i], radius[i], cat['flux'][nearest], number[i] >= 2, cat['compact'][nearest])
    val = (field[i] if original is not None else
           a.sample(ra[i], dec[i], masks, maps, workers))
    keys, sums = reduce(tag, val)
    # A separate literal construction of labels and sums using WCSLIB pixels.
    j = np.unique(np.r_[np.linspace(0, len(i) - 1, 32, dtype=int),
                        [np.argmin(abs(radius[i] - edge)) for edge in EDGES]])
    k = i[j]
    direct = a.audit.w.pixels(ra[k], dec[k], masks, maps)
    expected = np.zeros_like(sums)
    inverse = {tuple(row): n for n, row in enumerate(zip(*decode(keys), strict=True))}
    for u, row in enumerate(k):
        site = closest[row]
        bins = int(sum(radius[row] > EDGES)), int(sum(cat['flux'][site] >= FLUX))
        key = (levels[row], *bins, int(number[row] > 1), int(cat['compact'][site]))
        y = direct[u, ..., 0] - direct[u, ..., 1]
        expected[inverse[key]] += np.r_[1., y[:, 2] - y[:, 0], y[:, 1]]
    test_keys, actual = reduce(tag[j], val[j])
    test = np.zeros_like(sums)
    test[np.searchsorted(keys, test_keys)] = actual
    np.testing.assert_allclose(test, expected, atol=1.e-8, rtol=0.)
    return dict(group=keys, sums=sums, audit=np.r_[checks, len(audit), audit.max(),
                                                 len(j), np.max(abs(test - expected))])


def parts():
    yield None, ARCHIVE
    for item, path in a.parts():
        yield (item, path), path.with_name('marks_' + path.name)


def fetch(part, path, create=None):
    if not path.exists() and create is None:
        raise ValueError('run radio_marks_sums')
    if part is None:
        inputs = [d.PATH, z.p.PATH, d.a.BASE]
    else:
        item, saved = part
        inputs = [saved, item[-1], z.key(item[0], item[1][0])]
    version = signature(Path(__file__), Path(a.__file__), Path(s.__file__), Path(z.p.__file__),
                        Path(d.__file__), Path(s.c.__file__), b.pr.DATA / 'checksums.json',
                        z.p.rp.files.FILES['nvss'], *inputs)
    return b.pr.cached(path, version, create)


def combined():
    (part, path), *chunks = parts()
    gal = fetch(part, path)
    return (gal['group'], gal['sums']), z.merge([fetch(*p) for p in chunks])


def membership(data, keys):
    """Keys to the original 394 groups. Other groups cannot enter either model."""
    levels, *terms = decode(keys)
    i = np.isin(levels, data.levels)
    j = np.searchsorted(data.levels, levels[i])
    return i, j, [term[i] for term in terms]


def verify(data, items):
    peak = 0.
    for k, (keys, raw) in enumerate(items):
        mask, group, (binno, *_) = membership(data, keys)
        tab = np.zeros((len(data.levels), len(t.BINS), 9))
        idx = np.searchsorted(t.BINS, EDGES[binno])
        np.add.at(tab, (group, idx), raw[mask])
        np.testing.assert_array_equal(tab[..., 0], data.n[:, k, :-1])
        expected = data.sums[:, k, :-1].reshape(len(tab), len(t.BINS), 8)
        np.testing.assert_allclose(tab[..., 1:], expected, atol=1.e-7, rtol=1.e-10)
        peak = max(peak, abs(tab[..., 1:] - expected).max())
    return peak


def run(rebuild=False):
    todo = list(parts())
    rows = []
    with ExitStack() as stack:
        if rebuild or any(not p.exists() for _, p in todo):
            b.pr.check_inputs(b.CAPS + b.LAYERS + d.MAPS)
            cluster = s.c.clusters()[1]
            cat = z.p.raw()
            tree = cKDTree(z.o.rb.xyz(cat['ra'], cat['dec']))
            masks, maps = d.im.images(stack)
            workers = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        last = table = None
        for part, path in todo:
            if part is not None:
                item, _ = part
                name, spec, _ = item
                start, k = spec[:2]
                if (rebuild or not path.exists()) and last != name:
                    table = None
                    table = z.position(name)
                    last = name
            else:
                name, start = 'galaxies', 0

            def create():
                if part is None:
                    q, meta, field, hits = s.g.inputs()
                    ra, dec = q.ra.values, q.dec.values
                    group = 2 * s.rs.sky_blocks(ra, dec) + q.deep.values
                    old = meta, field, hits
                else:
                    ra, dec, group = [table[tag][k] for tag in ('ra', 'dec', 'group')]
                    group, old = group // 2, None
                return one(ra, dec, group, cat, tree, cluster, masks, maps, workers, old)

            saved = fetch(part, path, create)
            if rebuild:
                direct = create()
                for key in saved:
                    np.testing.assert_array_equal(saved[key], direct[key])
            q, multi, err, na, ea, npix, delta = saved['audit']
            n = int(saved['sums'][:, 0].sum())
            rows.append(dict(cap=name, start=start, hits=n, keys=len(saved['group']),
                bytes=path.stat().st_size, checked=q, multiple=multi, arcsec=err, act=na, act_error=ea,
                pixel_checks=npix, sum_error=delta, digest=signature(*saved.values())))
            print(name, start, n, path.stat().st_size, flush=True)
    error = verify(t.inputs(), combined())
    print('maximum old discrepancy', error)
    if not rebuild:
        write('audit', rows)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild', action='store_true')
    run(parser.parse_args().rebuild)
