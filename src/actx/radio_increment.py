"""Z133. Discrete completeness increments in a galaxy-weighted ACT aperture mean."""
import numpy as np
import pandas as pd

from . import radio_redistribution as r
from .compact import write_csv

c, z, t, p = r.c, r.z, r.t, r.p
MAPS = p.d.MAPS
MAIN = 4
SEED = 8152011
TILES = ['one', 'two', 'three', 'four_plus']
STEPS = ['above_one', 'above_two', 'above_three']
METHODS = ['initial', 'moved', 'increment']
REGIONS = ['middle', 'outer', 'joint']
FAMILY = STEPS + TILES + METHODS
COLUMNS = ['count', 'ngc', 'weight', 'groups', 'variable', 'one', 'above_three',
           'c_sum', 'excess', 'z_sum', 'clip_q', 'clip_response']


def write(key, rows):
    write_csv(z.ROOT / 'results' / ('radio_increment_' + key + '.csv'), pd.DataFrame(rows))


def select():
    data = t.inputs()
    mass = z.prepare(data, 'paired', 'A', False, False).mass
    ra, dec, cap, info, image = c.galaxy('A')
    level = 2 * p.s.rs.sky_blocks(ra, dec) + (info['ntile'] >= 3.)
    i = np.flatnonzero(np.isin(level, data.levels[mass > 0.]))
    i = i[p.s.distance(ra[i], dec[i], p.s.c.clusters()[1])[0] > 10.]
    group = np.searchsorted(data.levels, level[i])
    per = mass[group] / np.bincount(group)[group]
    np.testing.assert_allclose(np.bincount(group, weights=per, minlength=len(mass)), mass)
    info = {k: a[i] for k, a in info.items()}
    h = c.strata(group, cap[i], info)
    fields = (image[i, :, :, 0] - image[i, :, :, 1]).transpose(0, 2, 1).reshape(len(i), -1)
    levels, cell = np.unique(data.levels // 2, return_inverse=True)
    return 2*levels, (cell[group], cap[i], info, h, per, fields)


def reduce(label, fields, size):
    return np.column_stack([np.bincount(label, weights=f, minlength=size) for f in fields.T])


def increments(h, weight, x):
    """Each yielded column of mass and signal belongs to one step, with fixed denominator."""
    if not np.array_equal(weight, np.rint(weight)) or weight.min() < 1:
        raise ValueError('integer C')
    n = np.bincount(h)
    if (n == 0).any() or len(x) != len(h):
        raise ValueError('strata')
    mu = np.bincount(h, weights=weight) / n
    center = x - (reduce(h, x, len(n)) / n[:, None])[h]
    m = weight / mu[h] - 1.
    yield 1, np.arange(len(m)), abs(m)/2., m[:, None]*center
    for j in range(2, int(weight.max()) + 1):
        take = np.flatnonzero(weight >= j)
        frac = np.bincount(h[take], minlength=len(n)) / n
        # Only upper sites required. The field is centered on its full stratum.
        move = ((1. - frac) / mu)[h[take]]
        yield j, take, move, center[take] / mu[h[take], None]


def categories(tile, redshift, nh):
    tile = np.minimum(tile.astype(int), 4) - 1
    band = np.floor(10.*redshift).astype(int) - 4
    size = np.searchsorted([1, 4, 19], nh)
    return np.ravel_multi_index((tile, band, size), (4, 7, 4))


def group_sums(size, cell, cap, info, h, per, fields):
    n = np.bincount(h)
    w = info['weight_comp']
    u = c.normalize(h, w)
    clip = c.normalize(h, np.minimum(w, 3.))
    varied = np.bincount(h, weights=abs(u - 1.)) > 1.e-12
    k = categories(info['ntile'], info['z'], n[h])
    slot = cell * 112 + k
    unique = np.unique(np.stack([slot, h], axis=1), axis=0)
    if len(unique) != len(n) or np.any(np.bincount(h) == 0):
        raise ValueError('stratum crosses categories')
    np.testing.assert_allclose((np.bincount(h, weights=per)/n)[h], per, rtol=1.e-10)
    diagnostics = np.column_stack([np.ones(len(w)), cap == 0, per, 1./n[h], per*varied[h],
                        per*(w == 1.), per*(w > 3.), per*w, per*(w - 1.), per*info['z'],
                        .5*per*abs(clip - 1.), per*(clip - 1.)*fields[:, MAIN]])
    support = reduce(slot, diagnostics, size*112).reshape(size, 4, 7, 4, -1)
    nf = fields.shape[1] + 1
    values = np.zeros((size * 112, 5, nf))
    values[:, 0] = reduce(slot, np.column_stack([per, per[:, None] * fields]), size * 112)
    limit = int(w.max())
    exact = (cell * limit + w.astype(int) - 1)
    pieces = np.zeros((size, 2, limit, 2 + nf))
    for j, i, q, y in increments(h, w, fields):
        x = per[i, None] * np.column_stack([q, y])
        values[:, min(j, 4)] += reduce(slot[i], x, size*112)
        item = np.column_stack([np.ones(len(i)), per[i], x])
        if j == 1:
            pieces[:, 0] = reduce(exact, item, size*limit).reshape(size, limit, -1)
        else:
            pieces[:, 1, j-1] = reduce(cell[i], item, size)
    np.testing.assert_allclose(values[:, 1, 1:], values[:, 2:, 1:].sum(axis=1), atol=2.e-8)
    direct = reduce(slot, (per * (u-1.))[:, None]*fields, size*112)
    np.testing.assert_allclose(values[:, 1, 1:], direct, atol=2.e-8)
    if (values[:, 1, 0] - values[:, 2:, 0].sum(axis=1) > 1.e-8).any():
        raise ArithmeticError('net mass exceeds sum of increments')
    return values.reshape(size, 4, 7, 4, 5, nf), support, pieces

def ratio(y, m):
    return np.divide(y, m, out=np.full_like(y, np.nan, dtype=float), where=m > 0.)


def overlap(m, y):
    """Return arms, difference, overlap mass and supported categories in each draw."""
    a, b = m.reshape(len(m), 2, -1).transpose(1, 0, 2)
    harm = r.harmonic(a, b)
    total = harm.sum(axis=1)
    slope = r.j.normalize(y, -1, m).reshape(len(m), 2, -1)
    top = np.einsum('nrk,nk->nr', slope, harm)
    paired = ratio(top, total[:, None])
    return np.column_stack([paired, paired[:, 1] - paired[:, 0], total, (harm > 0.).sum(axis=1)])


def estimands(x):
    """Draw, region, tiles, redshift, size, type, (mass, numerator)."""
    m, y = x[..., 0], x[..., 1]
    init = m[..., 0]
    net = y[..., 1]
    parts = x.sum(axis=(1, 2, 3, 4))
    step = ratio(parts[:, 2:, 1], parts[:, :1, 0])
    tile = ratio(net.sum(axis=(1, 3, 4)), init.sum(axis=(1, 3, 4)))
    groups = [overlap(init, net), overlap(m[..., 1], net), overlap(m[..., 2:], y[..., 2:])]
    vals = np.stack(groups, axis=1)
    return np.column_stack([step, tile, vals[:, :, 2]]), vals


def compact(x, col, split=False):
    y = x[..., [0, 1+col]]
    return y if split else y.sum(axis=3, keepdims=True)


def jackknife(blocks, estimate):
    totals = [x.sum(axis=0) for x in blocks]
    base = estimate(np.stack(totals)[None])
    draws = []
    for j, x in enumerate(blocks):
        raw = [np.broadcast_to(y, x.shape) for y in totals]
        raw[j] = totals[j] - x
        draws.append(estimate(np.stack(raw, axis=1)))
    keep = np.concatenate(draws)
    se = np.sqrt(sum((len(d) - 1.) * d.var(axis=0) for d in draws))
    return base[0], se, keep.min(axis=0), keep.max(axis=0)


def test(levels, values, rows, scale, seed=SEED, reps=t.REPS):
    fold = t.assignment(levels)[0]
    blocks = z.collapse(levels, scale, values.reshape(len(values), -1), fold)
    shape = (-1, 2, *values.shape[1:])
    base = estimands(np.stack([v.sum(axis=0) for v in blocks]).reshape(shape))[0][0]
    rng = np.random.default_rng(seed)
    draws, support = [], []
    for start in range(0, reps, 240):
        num = min(reps - start, 240)
        draws_in = [rng.multinomial(len(v), np.full(len(v), 1./len(v)), size=num) @ v for v in blocks]
        d, s = estimands(np.stack(draws_in, axis=1).reshape(shape))
        valid = np.isfinite(d).all(axis=1)
        draws.append(d[valid])
        support.append(s[valid, :, -1])
    boots = np.concatenate(draws)
    usable = len(boots) >= .99*reps
    key = dict(width=scale[0], offset=scale[1], first=len(blocks[0]), second=len(blocks[1]),
               draws=len(boots), missing=reps-len(boots), usable=usable)
    count = np.concatenate(support)
    for j, name in enumerate(METHODS):
        rows['coverage'].append(dict(**key, method=name, minimum=count[:, j].min() if len(count) else 0,
                                     maximum=count[:, j].max() if len(count) else 0))
    if not usable:
        return
    err, cut, lower, upper = t.simultaneous(base, boots)
    for j, name in enumerate(FAMILY):
        rows['test'].append(dict(**key, metric=name, value=base[j], se=err[j],
                                 lo=lower[j], hi=upper[j], critical=cut))


def regional_splits(fold):
    return [fold == 0, fold == 1, np.ones(len(fold), dtype=bool)]


def unit(col):
    return dict(radius=p.d.RADII[col // len(MAPS)], field=MAPS[col % len(MAPS)])


def summarize(levels, values, support, pieces, rows):
    fold = t.assignment(levels)[0]
    masks = regional_splits(fold)
    for j, (area, mask) in enumerate(zip(REGIONS, masks, strict=True)):
        for k, tile in enumerate(['all'] + TILES):
            sl = slice(None) if k == 0 else slice(k - 1, k)
            for b in range(-1, 7):
                zs = slice(None) if b == -1 else slice(b, b+1)
                x = values[mask, sl, zs].sum(axis=(1, 2, 3))
                s = support[mask, sl, zs].sum(axis=(0, 1, 2, 3))
                a = x[:, 0, 0]
                if not a.any():
                    continue
                part = x.sum(axis=0)
                stats = {name: v for name, v in zip(COLUMNS, s, strict=True)}
                np.testing.assert_allclose(stats['weight'], a.sum())
                rows['support'].append(dict(area=area, tile=tile, zbin=4+b if b >= 0 else -1,
                    cells=(a > 0).sum(), effective=a.sum()**2 / (a@a), **stats,
                    q=part[1, 0]/a.sum(), extra=part[2:, 0].sum()/a.sum(),
                    initial=part[0, MAIN+1]/a.sum(), change=part[1, MAIN+1]/a.sum()))
    ref = pd.read_csv(z.ROOT / 'results' / 'radio_redistribution_levels.csv')
    ref = ref.query("comparison == 'region' and pop == 'A'")
    for row in rows['support']:
        if row['tile'] != 'all' or row['zbin'] != -1 or row['area'] == 'joint':
            continue
        for mode in ('comp', 'clip'):
            a = ref[(ref.arm == row['area']) & (ref.weights == mode) & (ref.field == 'y4')].iloc[0]
            pair = ([row['q'], row['change']] if mode == 'comp' else
                    [row['clip_q']/row['weight'], row['clip_response']/row['weight']])
            np.testing.assert_allclose(pair, [a.weight, a.direct], atol=1.e-12, rtol=1.e-10)
    for col in range(values.shape[-1] - 1):
        for split in (False, True):
            v = compact(values, col, split)
            blocks = [v[q] for q in masks[:2]]
            def stats(x):
                primary, aux = estimands(x)
                return np.column_stack([primary, aux.reshape(len(x), -1)])
            core, se, low, high = jackknife(blocks, stats)
            for i, label in enumerate(FAMILY):
                rows['effects'].append(dict(**unit(col), size=split, metric=label, value=core[i],
                    se=se[i], minimum=low[i], maximum=high[i]))
            parts = core[len(FAMILY):].reshape(3, 5)
            for label, part in zip(METHODS, parts, strict=True):
                rows['overlap'].append(dict(**unit(col), size=split, method=label, middle=part[0],
                      outer=part[1], difference=part[2], weight=part[3], classes=part[4]))
    # Cell deletions use separate regional means even in pooled increment estimates.
    for j, area in enumerate(REGIONS):
        def contributions(x):
            y = x.sum(axis=1) if j == 2 else x[:, j]
            return y / y[:, 0, :, 1].sum(axis=1)[:, None, None, None]
        blocs = [pieces[q] for q in masks[:2]]
        count = pieces[masks[j]].sum(axis=0)[..., 0]
        data, err, low, high = jackknife(blocs, contributions)
        for kind, name in enumerate(['value', 'threshold']):
            for idx in range(kind, pieces.shape[2]):
                loc = (kind, idx)
                for f, field in enumerate(data[loc][3:]):
                    rows['pieces'].append(dict(area=area, kind=name, number=idx+1,
                          **unit(f), count=count[loc], mass=data[loc][1], q=data[loc][2],
                          value=field, se=err[loc][3+f], minimum=low[loc][3+f], maximum=high[loc][3+f]))


def run():
    levels, args = select()
    rows = {k: [] for k in ['coverage', 'test', 'support', 'effects', 'overlap', 'pieces']}
    values, support, pieces = group_sums(len(levels), *args)
    del args
    summarize(levels, values, support, pieces, rows)
    primary = compact(values, MAIN)
    for scale in t.m.GRIDS:
        test(levels, primary, rows, scale)
    direct = pd.DataFrame(rows['effects']).query("radius == 2.1 and field == 'y4'")
    direct = direct[~direct['size']]
    check = pd.DataFrame(rows['test'][:len(FAMILY)])
    np.testing.assert_allclose(check.value, direct.value, atol=1.e-11)
    for key, items in rows.items():
        write(key, items)
    print(check[['metric', 'value', 'se', 'lo', 'hi']].to_string(index=False))


if __name__ == '__main__':
    run()
