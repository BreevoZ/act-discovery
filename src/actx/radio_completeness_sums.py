"""Z131. Local changes of the radio mixture under DESI completeness weights."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree

from . import radio_incidence as z
from .compact import signature, write_csv

p, t = z.p, z.t
s, a, b, o = p.s, p.a, p.b, p.o
TAGS = ['A', 'E'] + list(b.CAPS)
MODES = ['unit', 'comp', 'local', 'other', 'clip', 'catalogue']
FIELDS = ['z', 'ntile', 'frac_tlobs_tiles', 'weight', 'weight_comp']
SIZE = 240000


def write(key, rows):
    write_csv(z.ROOT / 'results' / ('radio_completeness_' + key + '.csv'), pd.DataFrame(rows))


def extra(hdu, i):
    tab = hdu[1].data
    return {key: np.asarray(tab[key.upper()][i], dtype=float) for key in FIELDS}


def galaxy(tag):
    """Use original catalogue row indices, and verify every position and weight."""
    keys = o.OPTICAL if tag == 'A' else p.ELG
    q = p.d.selected()[0] if tag == 'A' else p.population('E')[0]
    image = p.d.collect(q) if tag == 'A' else None
    cap, index = np.divmod(q.id.values, 10**9)
    if not np.isin(cap, [0, 1]).all():
        raise ValueError('unknown cap')
    data = {k: np.empty(len(q)) for k in FIELDS}
    for j, key in enumerate(keys):
        i = np.flatnonzero(cap == j)
        with fits.open(o.raw(key), memmap=True) as hdu:
            raw = hdu[1].data
            for k in ['ra', 'dec']:
                np.testing.assert_array_equal(raw[k.upper()][index[i]], q[k].values[i])
            for k, v in extra(hdu, index[i]).items():
                data[k][i] = v
    for k in ['z', 'weight']:
        np.testing.assert_array_equal(data[k], q[k].values)
    np.testing.assert_array_equal(data['ntile'] >= 3., q.deep.values)
    return q.ra.values, q.dec.values, cap, data, image


def randoms(tag):
    b.pr.check_inputs([tag])
    keep, _ = b.collect(tag)
    i = np.flatnonzero(keep)
    with fits.open(o.raw(tag), memmap=True) as hd:
        dec = hd[1].data['DEC'][i].astype(float)
        j = np.argsort(dec, kind='stable')
        ra = hd[1].data['RA'][i[j]].astype(float)
        table = extra(hd, i[j])
    cap = np.full(len(i), list(b.CAPS).index(tag))
    return ra, dec[j], cap, table, None


def strata(group, cap, info):
    tile = info['ntile'].astype(int)
    band = np.floor(10. * info['z']).astype(int)
    np.testing.assert_equal(tile, info['ntile'])
    if not (np.isfinite(info['frac_tlobs_tiles']).all() and np.all(info['frac_tlobs_tiles'] > 0.)):
        raise ValueError('invalid tile fraction')
    unique, label = np.unique(info['frac_tlobs_tiles'], return_inverse=True)
    key = np.ravel_multi_index((group, cap, tile, band, label),
                  (int(group.max()) + 1, 2, 32, 32, len(unique)))
    return np.unique(key, return_inverse=True)[1]


def normalize(label, weight):
    """Local normalization preserves every nonempty stratum, including singletons."""
    if not (np.isfinite(weight).all() and (weight > 0.).all()):
        raise ValueError('weight')
    n = np.bincount(label)
    if (n == 0).any():
        raise ValueError('incomplete stratum index')
    u = weight / (np.bincount(label, weights=weight) / n)[label]
    np.testing.assert_allclose(np.bincount(label, weights=u), n, rtol=2.e-12, atol=2.e-10)
    return u


def weights(group, cap, info, ng):
    code = strata(group, cap, info)
    comp, full = info['weight_comp'], info['weight']
    if not np.all(comp == np.rint(comp)) or comp.min() < 1.:
        raise ValueError('completeness counts')
    # The catalogue column has its original normalization until the two caps are merged.
    local = [normalize(code, x) for x in [comp, full, full / comp, np.minimum(comp, 3.)]]
    values = np.stack([np.ones(len(code)), *local, full])
    n = np.bincount(code)
    def per_group(x):
        return np.bincount(group, weights=x, minlength=ng)
    varied = np.bincount(code, weights=abs(values[1] - 1.)) > 1.e-12
    stats = np.stack([per_group(x) for x in (1. / n[code], n[code] == 1, varied[code],
                    comp > 3., comp, info['z'], comp > 1.)], axis=-1)
    moved = np.array([per_group(abs(w - 1.) / 2.) for w in values[:-1]])
    sq = np.array([per_group(w*w) for w in values])
    peak = np.zeros_like(sq)
    for j, weight in enumerate(values):
        np.maximum.at(peak[j], group, weight)
    return values, stats, moved, sq, peak


def measurements(y):
    f = y[..., 0] - y[..., 1]
    return np.column_stack([np.ones(len(y)), f[:, :, 2] - f[:, :, 0], f[:, :, 1]])


def reduce(key, obs, w):
    ids, k = np.unique(key, return_inverse=True)
    result = np.empty((len(ids), len(w), obs.shape[1]))
    for j, weight in enumerate(w):
        for r, field in enumerate(obs.T):
            result[:, j, r] = np.bincount(k, weights=weight * field)
    return ids, result


def build(tag, levels, cat, tree, clusters, masks, maps, workers):
    ra, dec, cap, data, image = galaxy(tag) if tag in ['A', 'E'] else randoms(tag)
    label = 2 * s.rs.sky_blocks(ra, dec) + (data['ntile'] >= 3.)
    use = np.flatnonzero(np.isin(label, levels))
    sel = use[s.distance(ra[use], dec[use], clusters)[0] > 10.]
    group = np.searchsorted(levels, label[sel])
    n = len(levels)
    w, support, moved, sq, peak = weights(group, cap[sel], {k: v[sel] for k, v in data.items()}, n)
    del data, cap, label
    table = np.zeros((n * p.NB, len(w), 9))
    literal = np.zeros((n, len(w), 2, 9))
    count = 0
    maxerr = 0.
    for j in range(0, len(sel), SIZE):
        sl = slice(j, j + SIZE)
        i = sel[sl]
        x, y = ra[i], dec[i]
        match = a.radio(x, y, cat, tree)
        mark = p.grouping(*match, cat)
        key = group[sl] * p.NB + mark
        field = image[i] if image is not None else a.a.sample(x, y, masks, maps, workers)
        obs = measurements(field)
        if not np.isfinite(obs).all():
            raise ValueError('nonfinite microwave field')
        q = np.linspace(0, len(x) - 1, 32, dtype=int)
        check = p.audit.w.pixels(x[q], y[q], masks, maps)
        np.testing.assert_allclose(check, field[q], atol=1.e-8, rtol=0.)
        count += len(q)
        maxerr = max(maxerr, np.max(abs(check - field[q])))
        k, part = reduce(key, obs, w[:, sl])
        table[k] += part
        # A separate pass only sees the distance cut and group, never the joint marks.
        key2 = group[sl] * 2 + (match[0] > 126.)
        for r, u in enumerate(w[:, sl]):
            ids, out = s.r.combine(key2, obs * u[:, None])
            literal[ids // 2, r, ids % 2] += out
        if j % (4 * SIZE) == 0:
            print(tag, j + len(i), '/', len(sel), flush=True)
    keys = np.flatnonzero(table[:, 0, 0] > 0.)
    raw = table.reshape(n, p.NB, len(w), 9)
    via = np.stack([raw[:, :72].sum(axis=1), raw[:, 72:].sum(axis=1)], axis=2)
    np.testing.assert_allclose(literal, via, atol=2.e-7, rtol=1.e-10)
    err = abs(literal - via).max()
    return dict(keys=keys, raw=table[keys], support=support, moved=moved, sq=sq, peak=peak,
                audit=np.array([len(sel), count, maxerr, err]))

def path(tag):
    if tag not in TAGS:
        raise ValueError('catalogue')
    return b.BASE / ('local_comp_' + tag + '.npz')


def version(tag, levels):
    deps = (p, a, a.a, p.d, p.d.im, p.s, p.s.c, p.z.p, o, o.vd, o.cd, o.pc, b, p.audit.w)
    paths = [p.d.PATH] if tag == 'A' else [b.path(tag)] if tag in b.CAPS else []
    return signature(Path(__file__), *[Path(k.__file__) for k in deps], *paths,
          b.pr.DATA / 'checksums.json', b.pr.DATA / 'sources.json',
          p.z.p.rp.files.FILES['nvss'], tag, levels, t.BINS)


def fetch(tag, levels, create=None):
    if not path(tag).exists() and create is None:
        raise ValueError('run radio_completeness_sums')
    saved = b.pr.cached(path(tag), version(tag, levels), create)
    if saved['raw'].shape != (len(saved['keys']), len(MODES), 9):
        raise ValueError('weight summary')
    return saved


def arrays(data):
    shape = (len(data.levels), p.NB, len(MODES), 9)
    parts = [fetch(tag, data.levels) for tag in TAGS]
    out = np.zeros((len(data.levels), 3, len(MODES), p.NB, 9))
    diagnostics = []
    for j, subset in enumerate([[parts[0]], [parts[1]], parts[2:]]):
        full = np.zeros((len(data.levels) * p.NB, len(MODES), 9))
        for item in subset:
            full[item['keys']] += item['raw']
        out[:, j] = full.reshape(shape).transpose(0, 2, 1, 3)
        diagnostics.append({k: sum(x[k] for x in subset) for k in ['support', 'moved', 'sq']})
        diagnostics[-1]['peak'] = np.maximum.reduce([x['peak'] for x in subset])
    return out, diagnostics


def verify(data, table):
    base, n, y = p.m.table(data, a.combined(), 'joint')
    rnd = np.zeros((len(data.levels), p.NB, 9))
    rnd[:, :-1, 0] = n[:, 1].reshape(len(n), -1)
    rnd[:, :-1, 1:] = y[:, 1].reshape(len(n), -1, 8)
    rnd[:, -1, 0] = base.n[:, 1, -1]
    rnd[:, -1, 1:] = base.sums[:, 1, -1].reshape(len(n), 8)
    old = np.stack([*(p.align([p.fetch(tag)], data.levels)[:, 0] for tag in ['A', 'E']), rnd], axis=1)
    np.testing.assert_array_equal(table[:, :, 0, :, 0], old[..., 0])
    np.testing.assert_allclose(table[:, :, 0], old, atol=2.e-7, rtol=1.e-10)
    count = table[:, :, :-1, :, 0].sum(axis=-1)
    np.testing.assert_allclose(count, np.broadcast_to(count[:, :, :1], count.shape),
                               atol=1.e-7, rtol=1.e-11)
    return abs(table[:, :, 0] - old).max()


def run(rebuild=False):
    data = t.inputs()
    rows = []
    with ExitStack() as stack:
        if rebuild or any(not path(tag).exists() for tag in TAGS):
            b.pr.check_inputs(b.LAYERS + p.d.MAPS)
            cat = p.z.p.raw()
            tree = cKDTree(o.rb.xyz(cat['ra'], cat['dec']))
            clusters = s.c.clusters()[1]
            masks, maps = p.d.im.images(stack)
            workers = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        for tag in TAGS:
            def create():
                return build(tag, data.levels, cat, tree, clusters, masks, maps, workers)
            saved = fetch(tag, data.levels, create)
            if rebuild:
                current = create()
                for k in saved:
                    np.testing.assert_array_equal(saved[k], current[k])
            n, pix, diff, regroup = saved['audit']
            rows.append(dict(tag=tag, n=int(n), keys=len(saved['keys']), pixels=int(pix),
                  error=diff, regroup=regroup, size=path(tag).stat().st_size, digest=signature(*saved.values())))
            print(rows[-1], flush=True)
    delta = verify(data, arrays(data)[0])
    print('max previous difference', delta, flush=True)
    if not rebuild:
        write('audit', rows)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild', action='store_true')
    run(parser.parse_args().rebuild)
