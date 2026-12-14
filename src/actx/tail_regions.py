"""Z137. Decompose a joint completeness shape discrepancy across regions and depths."""
import numpy as np
import pandas as pd
from scipy.stats import chi2

from . import tail_shape as y
from .inference import holm
from .compact import write_csv

s, t, z, tc, rank = y.s, y.t, y.z, y.tc, y.rank
AREAS = ['middle', 'outer', 'difference', 'joint']
MODES = ['observed', 'balanced', *s.CUTS[1:]]
SEED = 1566803
LABELS = [(f, k) for f in y.PIVOT for k in y.METRICS]


def write(key, rows):
    write_csv(z.ROOT / 'results' / ('tail_regions_' + key + '.csv'), pd.DataFrame(rows))


def table(d, tag='act', pair=y.PIVOT):
    labels = s.FIELDS[tag]
    indices = [0] + [1 + 2*labels.index(f)+j for f in pair for j in range(2)]
    raw = np.stack([y.matrix(x)[:, indices] for x in d[tag]], axis=1)
    np.testing.assert_allclose(raw[:, 0], raw[:, 1:].sum(axis=1), atol=4.e-8)
    return raw[:, 1:]


def components(left, right):
    a = np.stack([left, right], axis=1).reshape(len(left), 2, 3, 5)
    mass = a[..., 0]
    totals = a[..., 1:]
    if (mass <= 0.).any():
        raise ValueError('missing tile stratum')
    cells = totals / mass[..., None]
    common = 2./(1./mass).sum(axis=1)
    shared = common / common.sum(axis=1, keepdims=True)
    balance = np.einsum('nk,nrkd->nrd', shared, cells)
    original = totals.sum(axis=2) / mass.sum(axis=2, keepdims=True)
    regions = np.concatenate([original[:, :, None], balance[:, :, None], cells], axis=2)
    pooled = np.zeros((len(left), len(MODES), 4))
    pooled[:, 0] = totals.sum(axis=(1, 2))/mass.sum(axis=(1, 2))[:, None]
    pooled[:, 1] = balance.mean(axis=1)
    pooled[:, 2:] = totals.sum(axis=1)/mass.sum(axis=1)[..., None]
    delta = regions[:, 1] - regions[:, 0]
    return np.concatenate([regions, delta[:, None], pooled[:, None]], axis=1), shared


def valid(x):
    return np.all(x.reshape(len(x), 3, 5)[..., 0] > 0., axis=1)


def resample(blocks, reps=t.REPS, seed=SEED):
    rng = np.random.default_rng(seed)
    draw = np.empty((2, reps, 15))
    for j, x in enumerate(blocks):
        for i in range(0, reps, 250):
            a = draw[j, i:i+250]
            a[:] = rng.multinomial(len(x), np.full(len(x), 1./len(x)), size=len(a)) @ x
    use = valid(draw[0]) & valid(draw[1])
    if not use.any():
        return None, 0
    return components(*draw[:, use])[0], use.sum()


def deleted(blocks):
    total = [x.sum(axis=0, keepdims=True) for x in blocks]
    out = []
    for k, b in enumerate(blocks):
        raw = [np.broadcast_to(x, b.shape) for x in total]
        raw[k] = total[k] - b
        use = valid(raw[k])
        if use.any():
            out.append(components(*(x[use] for x in raw))[0])
    return np.concatenate(out)


def evaluate(point, cloud, loo, difference):
    """Compare a shape to all lines, or a four-component regional difference to zero."""
    cov = np.cov(cloud.T)
    rank.scaled(point, cov)
    if difference:
        def test(x):
            return rank.radius(np.zeros(4), x, cov)
        statistic = test(point[None])[0]
        leaves = test(loo)
        angle = np.nan
        degree = 4
    else:
        summary = rank.profile(point, cov)[0]
        statistic, angle = summary['minimum'], summary['angle']
        leaves = np.array([rank.profile(a, cov, check=False)[0]['minimum'] for a in loo])
        degree = 2
    q = rank.radius(point, cloud, cov)
    return dict(statistic=statistic, angle=angle, df=degree, upper=chi2.sf(statistic, degree),
                boot=((q >= statistic).sum()+1.)/(len(q)+1.), full95=np.quantile(q, .95, method='higher'),
                minimum=leaves.min(), maximum=leaves.max())


def summarize(meta, point, cloud, loo, rows):
    family = []
    for j, mode in enumerate(MODES):
        for i, area in enumerate(AREAS):
            loc = point[i, j]
            sim = cloud[:, i, j]
            deletion = loo[:, i, j]
            key = dict(**meta, mode=mode, area=area)
            main = (j < 2 and i < 3)
            if meta['width'] == 6 or main:
                result = evaluate(loc, sim, deletion, i == 2)
                report = dict(**key, **result)
                if main:
                    family.append(report)
                else:
                    rows['secondary'].append(report)
            if meta['width'] == 6:
                val = y.six(loc[None])[0]
                err, crit, low, high = t.simultaneous(val, y.six(sim))
                for k, (field, metric) in enumerate(LABELS):
                    rows['increments'].append(dict(**key, field=field, metric=metric, value=val[k],
                         se=err[k], lo=low[k], hi=high[k], critical=crit))
                cov = np.cov(sim.T)
                lower = {f'v{k}{l}': cov[k, l] for k in range(4) for l in range(k, 4)}
                rows['covariance'].append(dict(**key, **lower))
    if len(family) != 6:
        raise ArithmeticError('test count')
    for col in ['upper', 'boot']:
        for item, prob in zip(family, holm([x[col] for x in family]), strict=True):
            item[col+'_holm'] = prob
    rows['test'].extend(family)

def verify(rows):
    ref = pd.read_csv(z.ROOT/'results'/'tail_shape_effects.csv').query("tag == 'act'")
    ref = ref.set_index(['area', 'cut', 'field', 'metric'])
    for row in rows['increments']:
        if row['area'] == 'difference' or row['mode'] == 'balanced':
            continue
        cut = 'all' if row['mode'] == 'observed' else row['mode']
        if cut != 'all' and row['area'] != 'joint':
            continue
        old = ref.loc[row['area'], cut, row['field'], row['metric']]
        np.testing.assert_allclose(old.value, row['value'], atol=3.e-10)


def run():
    d = s.fetch()
    levels = 2*d['blocks']
    x = table(d)
    rows = {k: [] for k in ['test', 'secondary', 'increments', 'covariance', 'support', 'coverage']}
    for grid in t.m.GRIDS:
        blocks = z.collapse(levels, grid, x.reshape(len(levels), -1))
        obs, q = components(*(b.sum(axis=0, keepdims=True) for b in blocks))
        cloud, count = resample(blocks)
        loo = deleted(blocks)
        key = dict(width=grid[0], offset=grid[1], first=len(blocks[0]), second=len(blocks[1]),
            draws=count, missing=t.REPS-count, deletions=len(loo), usable=count >= .99*t.REPS)
        rows['coverage'].append(key)
        if key['usable']:
            summarize(key, obs[0], cloud, loo, rows)
        for i, raw in enumerate(blocks):
            w = raw.reshape(len(raw), 3, 5)[:, :, 0]
            for j, name in enumerate(s.CUTS[1:]):
                a = w[:, j]
                rows['support'].append(dict(**key, area=AREAS[i], tile=name, mass=a.sum(),
                    share=a.sum()/w.sum(), shared=q[0, j], cells=(a > 0.).sum(),
                    effective=a.sum()**2/(a@a), largest=a.max()/a.sum()))
    verify(rows)
    for key, data in rows.items():
        write(key, data)
    print(pd.DataFrame(rows['test'][:6])[['mode', 'area', 'statistic', 'upper', 'boot',
                    'upper_holm', 'boot_holm']].to_string(index=False))


if __name__ == '__main__':
    run()
