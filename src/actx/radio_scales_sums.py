"""Z120. Stream the missing radius combinations into compact random sums."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree

from . import radio_random as r, radio_random_audit as audit
from .compact import signature, write_csv

z, b, d = r.z, r.b, r.d
ROOT = z.o.ROOT
OFF = [(i, j) for i in range(3) for j in range(3) if i != j]


def write(key, rows):
    write_csv(ROOT / 'results' / ('radio_scales_' + key + '.csv'), pd.DataFrame(rows))


def crossed(groups, weights, bits, field):
    """First index of a pair selects the microwave profile, second the catalog event."""
    cells, i = np.unique(groups, return_inverse=True)
    if field.shape != (len(i), 4, 3, 2) or np.any(weights <= 0.) or not np.isfinite(field).all():
        raise ValueError('fields')
    x = csr_matrix((np.ones(len(i)), (i, np.arange(len(i)))), shape=(len(cells), len(i)))
    out = np.empty((len(cells), 3, 3, 2, 4, 9))
    for a in range(3):
        for v in range(3):
            out[:, a, v] = z.tally(x, z.design(bits, v), field[:, :, a], weights)
    return cells, out


def sample(t, cat, tree, masks, maps, workers):
    ra, dec = t['ra'], t['dec']
    n = len(ra)
    y = np.empty((n, 4, 3, 2))

    def fill(start):
        s = slice(start, start + 2048)
        y[s] = d.sample(ra[s], dec[s], masks, maps)

    list(workers.map(fill, range(0, n, 2048)))
    bits = z.radio(ra, dec, cat, tree)
    return crossed(t['group'], t['w'], bits, y)


def verify(name, tab, cat, tree, masks, maps, workers):
    """Compare all combinations with independent WCS pixels and declination scans."""
    i = np.random.default_rng(937833 + b.CAPS.index(name)).choice(len(tab['ra']), 234, replace=False)
    small = {k: v[i] for k, v in tab.items()}
    cells, out = sample(small, cat, tree, masks, maps, workers)
    y = audit.w.pixels(small['ra'], small['dec'], masks, maps)
    hits = audit.p.scan(small['ra'], small['dec'], cat['ra'], cat['dec'], 3.4)
    ref = np.zeros_like(out)
    for n, u in enumerate(np.searchsorted(cells, small['group'])):
        distance = hits[n][1]
        for v, rad in enumerate(d.RADII):
            disk = np.any(distance <= rad)
            annulus = np.any((distance > rad) & (distance <= rad * np.sqrt(2.)))
            for k, ok in enumerate([True, not disk, not annulus, not (disk or annulus)]):
                if ok:
                    for a in range(3):
                        f = np.r_[1., y[n, :, a].ravel()]
                        ref[u, a, v, 0, k] += f
                        ref[u, a, v, 1, k] += small['w'][n] * f
    np.testing.assert_allclose(out, ref, rtol=1.e-10, atol=1.e-7)
    return float(np.max(np.abs(out - ref)))


def pieces(name):
    for start, k, path in z.chunks(name):
        yield start, k, path, path.with_name('cross_' + path.name)


def read(name, spec, create=None):
    start, k, old, path = spec
    original = z.fetch(name, start, old)
    if not path.exists() and create is None:
        raise ValueError('run radio_scales_sums')
    key = signature(Path(__file__), Path(z.__file__), z.key(name, start), old, str(OFF))

    def build():
        groups, table = create()
        np.testing.assert_array_equal(groups, original['group'])
        for a in range(3):
            np.testing.assert_array_equal(table[:, a, a], original['sums'][:, a])
        return dict(group=groups, sums=np.stack([table[:, i, j] for i, j in OFF], axis=1))

    new = b.pr.cached(path, key, build)
    np.testing.assert_array_equal(new['group'], original['group'])
    result = np.empty((len(new['group']), 3, 3, 2, 4, 9))
    for a in range(3):
        result[:, a, a] = original['sums'][:, a]
    for n, (a, v) in enumerate(OFF):
        off = new['sums'][:, n]
        np.testing.assert_array_equal(off[:, :, :, 0], original['sums'][:, v, :, :, 0])
        np.testing.assert_array_equal(off[:, :, 0], original['sums'][:, a, :, 0])
        result[:, a, v] = off
    if result[:, 0, 0, 0, 0, 0].sum() != k.stop - k.start:
        raise ArithmeticError('random membership')
    return dict(group=new['group'], sums=result)


def combined():
    return z.merge([read(name, spec) for name in b.CAPS for spec in pieces(name)])


def run():
    b.pr.check_inputs(b.CAPS + b.LAYERS + d.MAPS)
    cat = z.p.raw()
    tree = cKDTree(z.o.rb.xyz(cat['ra'], cat['dec']))
    rows = []
    with ExitStack() as stack:
        masks, maps = d.im.images(stack)
        workers = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        for name in b.CAPS:
            t = z.position(name)
            err = verify(name, t, cat, tree, masks, maps, workers)
            print('audit', name, err, flush=True)
            for spec in pieces(name):
                start, k, old, path = spec

                def create():
                    return sample({key: v[k] for key, v in t.items()}, cat, tree, masks, maps, workers)

                data = read(name, spec, create)
                rows.append(dict(cap=name, start=start, stop=k.stop, groups=len(data['group']),
                                 audit=err, checked=234, bytes=path.stat().st_size,
                                 digest=signature(*data.values())))
                print(name, k.stop, len(t['ra']), rows[-1]['bytes'], flush=True)
            del t
    full = combined()
    old = z.combined()
    np.testing.assert_array_equal(full[0], old[0])
    for j in range(3):
        np.testing.assert_array_equal(full[1][:, j, j], old[1][:, j])
    write('audit', rows)


if __name__ == '__main__':
    run()
