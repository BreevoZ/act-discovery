"""Z127. Transfer a nearest-radio profile across the two disjoint DESI footprints."""
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation

from . import radio_central as c
from .compact import write_csv

a, h, s, m = c.a, c.h, c.s, c.m
BINS = np.array(c.RADII[:-1])    # the last category (beyond 144 arcsec) is implicit
COARSE = np.array([10, 60, 72, 126, 144])
TERMS = ['C', 'H', 'P', 'X60', 'X126']
TARGET = [0, 0, 0, 1, 1]
FOLDS = ['middle_ra', 'outer_ra', 'joint']
EST = ['measured', 'predicted', 'error']
SEED = 42139721
REPS = 19999
MARGIN = .002   # internal units of 1e-6 in y


def write(key, rows):
    write_csv(s.m.ROOT / 'results' / ('radio_transport_' + key + '.csv'), pd.DataFrame(rows))


@dataclass
class Sample:
    levels: np.ndarray
    mass: np.ndarray
    n: np.ndarray
    sums: np.ndarray
    edges: np.ndarray


class Model(NamedTuple):
    mass: np.ndarray
    measured: np.ndarray
    exposure: np.ndarray
    count: np.ndarray
    field: np.ndarray


def inputs():
    gal, subset, linked, _ = a.galaxies()
    design = h.SCENARIOS[0]
    region = h.intersect(gal, s.combined(), design)
    full, hit = c.hits(region, design, subset, a.combined(), linked)
    raw = np.diff(np.concatenate([np.zeros_like(full), hit[:, :, :-1], full], axis=2), axis=2)
    mass = region.table[:, 0, :, 0, 0, 0].sum(axis=1)
    if np.any(raw[..., 0] < 0.) or np.any(raw[:, :, -1, 0] <= 0.):
        raise ValueError('radio cells')
    y = c.profile(raw)[..., [3, 1], :]
    # Tiny residuals in empty bins are from subtraction of previously saved sums.
    empty = raw[..., 0] == 0.
    np.testing.assert_allclose(y[empty], 0., atol=1.e-8)
    y[empty] = 0.
    return Sample(region.level, mass, raw[..., 0], y, BINS)


def coarsen(data, edges):
    idx = np.searchsorted(data.edges, edges)
    np.testing.assert_array_equal(data.edges[idx], edges)
    if edges[-1] != data.edges[-1] or np.any(np.diff(edges) <= 0):
        raise ValueError('edges')
    ix = np.r_[0, idx + 1]
    return Sample(data.levels, data.mass, np.add.reduceat(data.n, ix, axis=2),
                  np.add.reduceat(data.sums, ix, axis=2), edges)


def assignment(levels):
    """Midpoints and conservative lower bound on separation of the two cell sets."""
    cells = levels // 2
    dec = (cells // 1000 + .5) * 6. - 90.
    width = 360. / np.rint(60. * np.cos(np.deg2rad(dec)))
    ra = (cells % 1000 + .5) * width
    fold = ((ra < 90.) | (ra >= 270.)).astype(int)
    i, j = np.flatnonzero(fold == 0), np.flatnonzero(fold == 1)
    sep = np.rad2deg(angular_separation(*[np.deg2rad(x) for x in
                        [ra[i, None], dec[i, None], ra[None, j], dec[None, j]]]))
    # A parallel followed by a meridian bounds the distance to any point in the cell.
    gap = np.min(sep - 6. - .5 * (width[i, None] + width[None, j]))
    return fold, gap


def contrasts(n, edges):
    """Survivor mass minus original mass in every disjoint separation bin."""
    if np.any(n < 0.) or np.any(n[..., -1] <= 0.):
        raise ValueError('empty tail')
    p = n / n.sum(axis=-1, keepdims=True)

    def cut(radius):
        b, = np.flatnonzero(edges == radius)
        survive = n * (np.arange(n.shape[-1]) > b)
        return survive / survive.sum(axis=-1, keepdims=True) - p

    central = cut(10)
    total = .5 * (cut(72) + cut(144))
    out = np.stack([central, total - central, total, cut(60), cut(126)], axis=-2)
    np.testing.assert_allclose(out.sum(axis=-1), 0., atol=1.e-14)
    return out


def expand(x, levels, axis):
    """Separate profile coefficients by depth without changing masses."""
    shape = (-1,) + (1,) * (x.ndim - 1)
    deep = (levels % 2).astype(bool).reshape(shape)
    return np.concatenate([x * ~deep, x * deep], axis=axis)


def model(data, depth=False):
    """Target means use individual groups. Training inputs use only survey randoms."""
    coeff = contrasts(data.n, data.edges)
    count = data.n[..., None, None]
    profile = np.divide(data.sums, count, out=np.zeros_like(data.sums), where=count > 0.)
    truth = np.stack([np.sum(coeff[:, :, j, :, None] * profile[:, :, :, k], axis=2)
                      for j, k in enumerate(TARGET)], axis=2)
    w = data.mass[:, None, None, None]
    # The open bin is a group-specific intercept with coefficient sum zero.
    den = data.n[:, 1, :-1]
    num = data.sums[:, 1, :-1] - den[..., None, None] * profile[:, 1, -1:]
    expo = coeff[..., :-1]
    if depth:
        den, num, expo = (expand(x, data.levels, axis) for x, axis in [(den, 1), (num, 1), (expo, 3)])
    return Model(data.mass, truth * w, expo * w, den, num)


def blocks(data, design, scale):
    fold, gap = assignment(data.levels)
    if gap <= 0.:
        raise ValueError('overlapping train/test bounds')
    sky = c.g.r.region(data.levels // 2, *scale)
    out = []
    for flag in [0, 1]:
        take = fold == flag
        out.append(Model(*(s.r.combine(sky[take], x[take])[1] for x in design)))
    return out


def total(block, weights):
    """Each row of weights is a bootstrap or deletion sample of the same region."""
    def left(x):
        y = weights @ x.reshape(len(x), -1)
        return y.reshape((len(y),) + x.shape[1:])
    return Model(*(left(x) for x in block))


def predict(test, train):
    if np.any(train.count <= 0.) or np.any(test.mass <= 0.):
        raise ValueError('missing training or target support')
    response = train.field / train.count[..., None, None]
    return np.stack([np.einsum('dpb,dbf->dpf', test.exposure[:, :, j], response[:, :, k])
                     for j, k in enumerate(TARGET)], axis=2)


def evaluate(first, second):
    """Both fold predictions are trained across the gap. Pool the held-out numerators."""
    a1, a2 = predict(first, second), predict(second, first)
    obs1, obs2 = first.measured, second.measured
    w1, w2 = first.mass, second.mass

    def panel(x, y):
        pooled = np.stack([x, y, x + y], axis=1)
        mass = np.stack([w1, w2, w1 + w2], axis=1)
        value = pooled / mass[..., None, None, None]
        return np.concatenate([value, value[:, :, 0:1] - value[:, :, 1:2]], axis=2)

    truth, fitted = panel(obs1, obs2), panel(a1, a2)
    # draw, evaluation fold, sample, contrast, map, estimator
    return np.stack([truth, fitted, truth - fitted], axis=-1)


def resample(group, reps=REPS, seed=SEED):
    sizes = [len(x.mass) for x in group]
    if min(sizes) < 4:
        raise ValueError('too few cells')
    weights = [np.ones((1, n)) for n in sizes]
    ref = [total(x, w) for x, w in zip(group, weights, strict=True)]
    obs = evaluate(*ref)[0]
    loo = []
    for j, n in enumerate(sizes):
        terms = [total(x, np.ones((n, len(x.mass)))) for x in group]
        terms[j] = total(group[j], 1. - np.eye(n))
        loo.append(evaluate(*terms))
    rng = np.random.default_rng(seed)
    draws = np.empty((reps,) + obs.shape)
    for i in range(0, reps, 400):
        m0 = min(400, reps - i)
        w = [rng.multinomial(n, np.full(n, 1. / n), size=m0) for n in sizes]
        draws[i:i+m0] = evaluate(*(total(x, v) for x, v in zip(group, w, strict=True)))
    return obs, draws, loo, ref


def simultaneous(value, draws, cover=.95):
    se = draws.std(axis=0, ddof=1)
    if np.any(se <= 0.) or not np.isfinite(se).all():
        raise ArithmeticError('degenerate external predictions')
    q = np.quantile(np.max(abs(draws - value) / se, axis=1), cover, method='higher')
    return se, q, value - q * se, value + q * se


def reproduce(data, design):
    """Verify all measured paired values through the existing group normalizations."""
    group = s.r.combine(data.levels // 2, design.measured)
    old = pd.read_csv(s.m.ROOT / 'results/radio_central_blocks.csv').query("area == 'act'")
    for label, obs, columns in [('aperture', [0, 1, 2], ['C', 'H', 'total']),
                                ('center', [4], ['total'])]:
        t = old[old.term == label]
        np.testing.assert_array_equal(group[0], t.cell)
        np.testing.assert_allclose(group[1][:, 0, obs, 0] - group[1][:, 1, obs, 0],
                                   t[columns].values, atol=1.e-8, rtol=1.e-10)
    trace = pd.read_csv(s.m.ROOT / 'results/radio_central_trace.csv')
    total = design.measured.sum(axis=0) / data.mass.sum()
    for i, pop in enumerate(h.POP[:2]):
        for j, layer in enumerate(m.LAYERS):
            mask = ((trace.area == 'act') & (trace.layer == layer) & (trace['sample'] == pop) &
                    (trace.obs == 'center') & (trace.radius == '60'))
            check, = trace.loc[mask, 'value']
            np.testing.assert_allclose(total[i, 3, j], check, atol=1.e-10, rtol=1.e-10)


def analyze(data, label, depth, scale, rows):
    design = model(data, depth)
    if scale == (6, 0):
        reproduce(data, design)
    group = blocks(data, design, scale)
    obs, draws, loo, ref = resample(group)
    se = draws.std(axis=0, ddof=1)
    jack = np.sqrt(sum((len(x) - 1) * np.var(x, axis=0) for x in loo))
    low, high = np.concatenate(loo).min(axis=0), np.concatenate(loo).max(axis=0)
    u = obs[2, 2, :, 0, 2]
    sample = draws[:, 2, 2, :, 0, 2]
    e, q, lo, hi = simultaneous(u, sample)
    sizes = [len(x.mass) for x in group]
    for j, term in enumerate(TERMS):
        ix = 2, 2, j, 0
        value = obs[ix]
        rows['test'].append(dict(model=label, width=scale[0], offset=scale[1],
                blocks_a=sizes[0], blocks_b=sizes[1], term=term, observed=value[0],
                predicted=value[1], forecast_se=se[ix][1], error=value[2], se=e[j],
                jack=jack[ix][2], minimum=low[ix][2], maximum=high[ix][2],
                critical=q, lo=lo[j], hi=hi[j], within=int(lo[j] > -MARGIN and hi[j] < MARGIN)))
    if scale != (6, 0):
        return
    print(label, 'discrepancies', u * 1000., 'critical', q, flush=True)
    for k, name in enumerate(FOLDS[:2]):
        response = ref[k].field[0] / ref[k].count[0, :, None, None]
        for i, count in enumerate(ref[k].count[0]):
            tag, v = divmod(i, len(data.edges))
            for j, layer in enumerate(m.LAYERS):
                rows['profile'].append(dict(model=label, training=name,
                    depth=str(tag) if depth else 'all', edge=data.edges[v], n=int(count),
                    layer=layer, aperture=response[i, 0, j], center=response[i, 1, j]))
    for k, name in enumerate(FOLDS):
        for i, pop in enumerate(h.POP):
            for j, term in enumerate(TERMS):
                for l, layer in enumerate(m.LAYERS):
                    key = k, i, j, l
                    rows['main'].append(dict(model=label, validation=name, sample=pop,
                        term=term, layer=layer, **{n: obs[key][r] for r, n in enumerate(EST)},
                        **{n + '_se': se[key][r] for r, n in enumerate(EST)},
                        jack=jack[key][2], minimum=low[key][2], maximum=high[key][2]))
    if label == 'fine':
        for i, left in enumerate(TERMS):
            for j, right in enumerate(TERMS):
                rows['cov'].append(dict(left=left, right=right,
                    covariance=np.cov(sample[:, i], sample[:, j])[0, 1],
                    correlation=np.corrcoef(sample[:, i], sample[:, j])[0, 1]))


def run():
    data = inputs()
    fold, gap = assignment(data.levels)
    rows = {k: [] for k in ['test', 'main', 'support', 'profile', 'cov']}
    for k, name in enumerate(FOLDS[:2]):
        i = fold == k
        rows['support'].append(dict(fold=name, cells=len(np.unique(data.levels[i] // 2)),
            groups=i.sum(), mass=data.mass[i].sum(), galaxies=data.n[i, 0].sum(),
            randoms=data.n[i, 1].sum(), min_gap_deg=gap))
    print(rows['support'], flush=True)
    for scale in m.GRIDS:
        analyze(data, 'fine', False, scale, rows)
    analyze(coarsen(data, COARSE), 'coarse', False, (6, 0), rows)
    analyze(data, 'depth', True, (6, 0), rows)
    for k, v in rows.items():
        write(k, v)
    print(pd.DataFrame(rows['test'][:5]).to_string(index=False))


if __name__ == '__main__':
    run()
