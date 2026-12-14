"""Z136. Test a common completeness response shape for y and lensing on identical LRGs."""
import numpy as np
import pandas as pd
from scipy.stats import f as fisher

from . import tail_shape_sums as s, tail_rank as rank
from .compact import write_csv

t, z, tc = s.t, s.z, s.tc
PIVOT = 'y4_21', 'mv_low'
SEED = 193211715
METRICS = ['d21', 'd32', 'curve']


def write(key, rows):
    write_csv(z.ROOT/('results/tail_shape_'+key+'.csv'), pd.DataFrame(rows))


def summarize(levels, tag, cut, x, rows):
    fields = s.FIELDS[tag]
    fold = t.assignment(levels)[0]
    for j, area in enumerate(s.v.REGIONS):
        select = (fold == j) | (j == 2)
        if cut != 'all' and j != 2:
            continue
        mass = x[select, :, 0].sum(axis=0)
        alive = (mass > 0.)
        raw = x[:, alive]*select[:, None, None]
        blocks = z.collapse(levels, (6, 0), raw.reshape(len(x), -1), fold)
        def estimate(values):
            table = values.reshape(len(values), raw.shape[1], -1)
            return s.v.ratio(table[..., 1:], table[..., :1])
        val, se, deleted = z.leave(blocks, estimate)
        if not np.isfinite(deleted).all():
            raise ValueError('missing deletion support')
        for i, metric in enumerate(np.asarray(tc.TERMS)[alive]):
            for k, field in enumerate(fields):
                sample = deleted[:, i, k]
                rows['effects'].append(dict(tag=tag, cut=cut, area=area, metric=metric, field=field,
                     value=val[i, k], se=se[i, k], minimum=sample.min(), maximum=sample.max()))


def matrix(x):
    d21, d32, diff = [x[:, tc.TERMS.index(label)] for label in METRICS]
    np.testing.assert_array_equal(d21[:, 0], d32[:, 0])
    np.testing.assert_array_equal(d21[:, 0], diff[:, 0])
    np.testing.assert_allclose(d32[:, 1:]-d21[:, 1:], diff[:, 1:], atol=4.e-8)
    return np.column_stack([d21[:, 0], np.stack([d21[:, 1:], d32[:, 1:]], axis=-1).reshape(len(x), -1)])


def six(x):
    pairs = x.reshape(len(x), 2, 2)
    return np.concatenate([pairs, np.diff(pairs, axis=-1)], axis=-1).reshape(len(x), -1)


def comparisons(tag, cut, grid):
    fields = s.FIELDS[tag]
    targets = [PIVOT]
    if tag == 'joint':
        targets.extend([('y4_21', 'pr_MV_low'), ('mv_low', 'pr_MV_low')])
    if grid == (6, 0) and cut == 'all':
        targets += [(key, 'mv_low') for key in ['y4_12', 'y4_24', 'cib4_21', 'triple_21', 'tsznull_21']]
        targets += [('y4_21', k) for k in fields[len(s.Y):] if k not in ['mv_low', 'pr_MV_low']]
    return targets


def pair_check(fields, indices, key, point, draws, deleted, rows):
    desc = dict(**key, left=fields[0], right=fields[1])
    center = point[indices]
    cloud = draws[:, indices]
    cov = np.cov(cloud.T)
    info, segments = rank.profile(center, cov)
    dist = rank.radius(center, cloud, cov)
    full = np.quantile(dist, .95, method='higher')
    upper = ((dist >= info['minimum']).sum()+1.)/(1.+len(dist))
    check = dict(boot_critical=full, boot_upper=upper, strict=info['minimum'] > full)
    if fields == PIVOT and key['cut']=='all' and key['tag']=='act':
        n = key['first']+key['second']-2
        check.update(hotelling=2.*n/(n-1.)*fisher.ppf(.95, 2, n-1))
        if key['width']==6:
            trial = [rank.profile(x[indices], cov, check=False)[0]['minimum'] for x in deleted]
            check.update(loo_min=min(trial), loo_max=max(trial))
            angle = np.arange(-90., 90.001, .25)
            q = rank.grid(center, cov, np.deg2rad(angle))
            for u, statistic in zip(angle, q, strict=True):
                rows['profile'].append(dict(angle=u, statistic=statistic, critical=info['critical'], bootstrap=full))
    for lo, hi in segments:
        rows['sets'].append(dict(**desc, lo=lo, hi=hi))
    summary = {'x'+str(j): v for j, v in enumerate(center)}
    summary.update({'cov'+str(i)+str(j): cov[i, j] for i in range(4) for j in range(i, 4)})
    rows['rank'].append(dict(**desc, **info, **check, **summary))
    y, sims = six(center[None])[0], six(cloud)
    se, crit, lower, upper_ci = t.simultaneous(y, sims)
    for k in range(6):
        rows['tests'].append(dict(**desc, field=fields[k//3], metric=METRICS[k%3], value=y[k],
                       se=se[k], critical=crit, lo=lower[k], hi=upper_ci[k]))


def test(levels, tag, cut, x, scale, rows):
    labels = s.FIELDS[tag]
    data = matrix(x)
    groups = z.collapse(levels, scale, data)
    def estimate(values):
        return s.v.ratio(values[:, 1:], values[:, :1])
    point, _, deleted = z.leave(groups, estimate)
    raw = z.boot(groups, seed=SEED)
    keep = raw[:, 0] > 0.
    info = dict(tag=tag, cut=cut, width=scale[0], offset=scale[1], first=len(groups[0]),
                  second=len(groups[1]), draws=keep.sum(), missing=(~keep).sum())
    rows['coverage'].append(info)
    if keep.mean() < .99:
        return
    draws = estimate(raw[keep])
    for fields in comparisons(tag, cut, scale):
        cols = [2*labels.index(f)+j for f in fields for j in range(2)]
        pair_check(fields, cols, info, point, draws, deleted, rows)


def verify(rows):
    effects = pd.DataFrame(rows['effects'])
    target = effects[effects.area == 'joint'].set_index(['tag', 'cut', 'field', 'metric'])
    for row in rows['tests']:
        k = row['tag'], row['cut'], row['field'], row['metric']
        np.testing.assert_allclose(target.loc[k].value, row['value'], atol=1.e-10)


def run():
    rows = {key: [] for key in ['effects', 'rank', 'sets', 'tests', 'profile', 'coverage']}
    data = s.fetch()
    levels = 2*data['blocks']
    for name in s.FIELDS:
        for i, cut in enumerate(s.CUTS):
            x = data[name][i]
            summarize(levels, name, cut, x, rows)
            if name != 'original':
                for grid in (t.m.GRIDS if i == 0 else [(6, 0)]):
                    test(levels, name, cut, x, grid, rows)
    verify(rows)
    for key, records in rows.items():
        write(key, records)
    print(pd.DataFrame(rows['rank']).query("left == 'y4_21' and right == 'mv_low' and cut == 'all'")[
          ['tag','width','offset','minimum','upper_p','boot_upper','angle','degrees']].to_string(index=False))


if __name__ == '__main__':
    run()
