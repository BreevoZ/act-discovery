"""Z129c. Independent mean differences and sensitivity to shared optical sites."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import radio_populations as h

p, t, m = h.p, h.t, h.m
a, s, b, d, o = p.a, p.s, p.b, p.d, p.o
KEPT = np.r_[np.repeat(t.BINS, 8), np.inf] > 126.


def remove(item, keys, sums):
    """Subtract complete grouped site vectors. Guard against missing or empty keys."""
    if not np.isin(keys, item['group']).all() or len(np.unique(keys)) != len(keys):
        raise ValueError('missing or repeated key')
    out = item['sums'].copy()
    out[np.searchsorted(item['group'], keys)] -= sums
    if np.any(out[:, 0] < 0.):
        raise ValueError('negative occupancy')
    empty = out[:, 0] == 0.
    np.testing.assert_allclose(out[empty], 0., atol=1.e-8)
    out[empty] = 0.
    return dict(group=item['group'], sums=out)


def subsets():
    original = p.fetch('E')
    yield 0, original
    q, _, _ = p.population('E')
    sep = s.distance(q.ra.values, q.dec.values, s.c.clusters()[1])[0]
    q = q.iloc[np.flatnonzero(sep > 10.)].reset_index(drop=True)
    np.testing.assert_equal(len(q), original['flow'][-1])
    lrgs = o.source()
    tree = cKDTree(o.rb.xyz(lrgs.ra.values, lrgs.dec.values))
    arcsec = d.im.ARCMIN / 60.
    dist, j = tree.query(o.rb.xyz(q.ra.values, q.dec.values), workers=3,
                         distance_upper_bound=2. * np.sin(11. * arcsec / 2.))
    i = np.flatnonzero(np.isfinite(dist))
    q = q.iloc[i].reset_index(drop=True)
    sep = 60. * abs(o.geo.vector(q.ra.values, q.dec.values,
                         lrgs.ra.values[j[i]], lrgs.dec.values[j[i]]))
    np.testing.assert_array_equal([(sep <= k).sum() for k in [.001, 1., 10.]], original['overlap'])
    use = sep <= 10.
    q, sep = q.iloc[np.flatnonzero(use)].reset_index(drop=True), sep[use]
    del lrgs, tree
    ra, dec = q.ra.values, q.dec.values
    cat = p.z.p.raw()
    match = a.radio(ra, dec, cat, cKDTree(o.rb.xyz(cat['ra'], cat['dec'])))
    mark = p.grouping(*match, cat)
    level = 2 * s.rs.sky_blocks(ra, dec) + q.deep.values
    code = p.key(level, q.z.values, mark)
    b.pr.check_inputs(b.LAYERS + d.MAPS)
    with ExitStack() as stack:
        masks, maps = d.im.images(stack)
        workers = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        field = a.a.sample(ra, dec, masks, maps, workers)
    for cut in [1, 10]:
        ii = sep <= cut
        key, raw = a.reduce(code[ii], field[ii])
        np.testing.assert_equal(raw[:, 0].sum(), ii.sum())
        yield cut, remove(original, key, raw)


def direct(n, y):
    """Actual shift in a mean. Pass either observed sums or fitted profile times counts."""
    if (n.sum(axis=1) <= 0.).any() or (n[:, KEPT].sum(axis=1) <= 0.).any():
        raise ValueError('no support')
    before = y.sum(axis=1) / n.sum(axis=1)
    after = y[:, KEPT].sum(axis=1) / n[:, KEPT].sum(axis=1)
    return after - before


def evaluate(first, second, wt, fold, numer, denom, cells):
    """Loop over actual stratum means and refit both profiles at every omission."""
    group, band = np.nonzero(wt > 0.)
    mass = wt[group, band]
    if set(fold[group]) != {0, 1}:
        raise ValueError('folds')
    cnt = [x[group, band, :, 0] for x in (first, second)]
    measured = [direct(n, x[group, band, :, 5])
                for x, n in zip((first, second), cnt, strict=True)]
    cells = np.asarray(cells)
    omissions = np.unique(cells)
    if np.any(cells < 0):
        raise ValueError('invalid sky index')
    rows, side = [], []
    for omit in np.r_[-1, omissions]:
        live = cells != omit
        model = np.zeros((2, len(KEPT)))
        for j in range(2):
            train = live & (fold != j)
            counts = denom[train].sum(axis=0)
            if np.any(counts <= 0.):
                raise ValueError('empty training category')
            model[j, :-1] = numer[train].sum(axis=0) / counts
        predict = [direct(n, n * model[fold[group]]) for n in cnt]
        w = mass * live[group]
        x = np.average(measured[0] - measured[1], weights=w)
        y = np.average(predict[0] - predict[1], weights=w)
        rows.append([x, y, x - y])
        if omit >= 0:
            j, = np.unique(fold[~live])
            side.append(j)
    return np.asarray(rows), np.asarray(side)


def jack(x, side):
    return np.sqrt(sum((len(v) - 1.) * v.var(axis=0) for j in range(2)
                       for v in [x[1:][side == j]]))


def run():
    base, n, y = m.table(t.inputs(), a.combined(), 'joint')
    den = n[:, 1].reshape(len(n), -1)
    offset = base.sums[:, 1, -1, 1, 0] / base.n[:, 1, -1]
    num = y[:, 1, :, :, 1, 0].reshape(den.shape) - den * offset[:, None]
    fold = t.assignment(base.levels)[0]
    prev = pd.read_csv(s.m.ROOT / 'results' / 'radio_populations_main.csv')
    prev = prev.query("validation == 'joint' and term == 'X126' and layer == 'y4'").set_index('label')
    results, ref, rows = {}, {}, []
    for cut, item in subsets():
        for label, narrow in [('paired', False), ('overlap', True)]:
            first, second = [p.align([entry], base.levels, narrow, narrow)
                             for entry in [p.fetch('A'), item]]
            new = h.harmonic([first, second])
            count = second[..., 0].sum(axis=2)
            if not cut:
                ref[label] = (new, count)
            original, n0 = ref[label]
            for mode in (['refit', 'fixed'] if cut else ['refit']):
                wt = new if mode == 'refit' else original * (second[:, :, -1, 0] > 0.)
                v, side = evaluate(first, second, wt, fold, num, den, base.levels // 2)
                se = jack(v, side)
                lo, hi = v[1:, -1].min(), v[1:, -1].max()
                if not cut:
                    row = prev.loc[label + '_A-E']
                    np.testing.assert_allclose(np.r_[v[0], se, lo, hi],
                        row[h.FIELDS + [k + '_se' for k in h.FIELDS] + ['min_error', 'max_error']].to_numpy(dtype=float),
                        atol=1.e-11, rtol=0.)
                    results[label] = v
                diff = v - results[label]
                selected = wt > 0.
                rows.append(dict(design=label, cut=cut, weights=mode, strata=selected.sum(),
                    sites=int(count[selected].sum()), removed=int((n0-count)[original > 0.].sum()),
                    lost_strata=int(((original > 0.) & ~selected).sum()),
                    observed=v[0, 0], predicted=v[0, 1], error=v[0, 2], se=se[2],
                    min_error=lo, max_error=hi, delta=diff[0, 2], delta_se=jack(diff, side)[2]))
                print(rows[-1], flush=True)
    p.write('coincident', rows)


if __name__ == '__main__':
    run()
