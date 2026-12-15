"""Z138. Pairwise spectral and rank tests after concentrating the microwave window."""
import numpy as np
import pandas as pd
from scipy.stats import chi2

from . import tail_shape as y, tail_window_sums as a
from .inference import holm

s, t, z, rank, tc = y.s, y.t, y.z, y.rank, y.tc
MAIN = [('change', k+'_broad', 'y4_broad') for k in ['cib4', 'triple']] + [
        ('shape', k+'_broad', 'mv_low') for k in ['y4', 'cib4', 'triple']]
REF = [(m, l.replace('_broad', '_21'), r.replace('_broad', '_21')) for m,l,r in MAIN]
NULLS = [('shape', 'y4_broad', k) for k in a.LOW[1:]] + [('shape', 'tsznull_broad', 'mv_low')]
STD = (6, 0)
SEED = y.SEED


def stats(center, draws, mode):
    """Paired equality in two coordinates, or common direction for two pairs."""
    cov = np.cov(draws.T)
    if center.shape != (4,) or draws.shape != (len(draws), 4):
        raise ValueError('two bivariate estimates')
    full = {'v'+str(i)+str(j): cov[i, j] for i in range(4) for j in range(i, 4)}
    full.update({'x'+str(i): val for i,val in enumerate(center)})
    if mode == 'shape':
        info, _ = rank.profile(center, cov)
        statistic = info['minimum']
        angle = info['angle']
        distance = rank.radius(center, draws, cov)
    elif mode == 'change':
        u = center[:2]-center[2:]
        cloud = draws[:, :2]-draws[:, 2:]
        v = np.cov(cloud.T)
        if np.linalg.eigvalsh(v)[0] <= 0.:
            raise ArithmeticError('singular comparison')
        statistic = u @ np.linalg.solve(v, u)
        distance = rank.radius(u, cloud, v)
        np.testing.assert_allclose(statistic, rank.radius(np.zeros(2), u[None], v)[0], atol=1.e-11)
        angle = np.nan
    else:
        raise ValueError('unknown test')
    p = (1. + np.sum(distance >= statistic))/(len(draws)+1.)
    return dict(statistic=statistic, angle=angle, upper=chi2.sf(statistic, 2), boot=p,
                critical=np.quantile(distance, .95, method='higher'), **full)


def adjust(rows, expected=5):
    if len(rows) != expected:
        raise ValueError('test count')
    for name in ['upper', 'boot']:
        adjusted = holm([r[name] for r in rows])
        for row, p in zip(rows, adjusted, strict=True):
            row[name+'_holm'] = p


def bootstrap(blocks, seed=SEED):
    mean = sum(r.sum(axis=0) for r in blocks)
    draws = z.boot(blocks, seed=seed)
    keep = draws[:, 0] > 0.
    if mean[0] <= 0. or keep.mean() < .99:
        return None, None, keep.sum()
    return mean[1:]/mean[0], draws[keep, 1:]/draws[keep, :1], keep.sum()


def changes(levels, tab, fields, grid, area, rows, tag):
    """The two increments use exactly the same denominators for all maps."""
    main = (tag == 'both' and area == 'joint')
    raw = y.matrix(tab)
    if raw.shape[1] != 1+2*len(fields):
        raise ValueError('fields')
    fold = t.assignment(levels)[0]
    raw = raw*((fold == s.v.REGIONS.index(area)) | (area == 'joint'))[:, None]
    groups = z.collapse(levels, grid, raw, fold)
    point, draws, count = bootstrap(groups)
    meta = dict(sample=tag, area=area, width=grid[0], offset=grid[1], n=count)
    rows['coverage'].append(dict(**meta, mass=raw[:, 0].sum(),
                  first=(groups[0][:, 0]>0.).sum(), second=(groups[1][:, 0]>0.).sum(), usable=point is not None))
    if point is None:
        return
    tests = (MAIN if main else [])
    diagnostics = ([] if main or tag == 'original' else MAIN) + REF
    if tag != 'original' and grid == STD:
        diagnostics += NULLS
    family = []
    for mode, left, right in tests+diagnostics:
        cols = [2*fields.index(f)+j for f in [left, right] for j in range(2)]
        result = stats(point[cols], draws[:, cols], mode)
        row = dict(**meta, mode=mode, left=left, right=right, **result)
        if (mode,left,right) in tests:
            family.append(row)
        else:
            rows['secondary'].append(row)
    if main:
        adjust(family)
        rows['test'].extend(family)
    if grid != STD:
        return
    pairs = point.reshape(-1, 2)
    cloud = draws.reshape(len(draws), -1, 2)
    for f in fields:
        j = fields.index(f)
        references = ['none']
        if f.split('_')[0] in ('cib4', 'triple'):
            references.append('y4_'+f.split('_')[1])
        if f in a.BROAD:
            references.append(f.replace('_broad', '_21'))
        for g in references:
            val, samp = pairs[j].copy(), cloud[:, j].copy()
            if g != 'none':
                val -= pairs[fields.index(g)]
                samp -= cloud[:, fields.index(g)]
            values = np.r_[val, val[1]-val[0]]
            samples = np.column_stack([samp, samp[:, 1]-samp[:, 0]])
            sigma, critical, lo, hi = t.simultaneous(values, samples)
            for i, metric in enumerate(y.METRICS):
                rows['estimates'].append(dict(**meta, field=f, reference=g, metric=metric, value=values[i],
                         se=sigma[i], critical=critical, lo=lo[i], hi=hi[i]))

def effects(levels, tab, fields, area, rows, tag):
    fold = t.assignment(levels)[0]
    use = (fold == s.v.REGIONS.index(area)) | (area == 'joint')
    group = z.collapse(levels, STD, tab.reshape(len(tab), -1)*use[:, None], fold)
    def estimate(x):
        a = x.reshape(len(x), len(tc.TERMS), len(fields)+1)
        return s.v.ratio(a[..., 1:], a[..., :1])
    point, se, deleted = z.leave(group, estimate)
    for j, term in enumerate(tc.TERMS):
        for k, f in enumerate(fields):
            rows['effects'].append(dict(sample=tag, area=area, metric=term, field=f, value=point[j,k],
                   se=se[j,k], minimum=deleted[:,j,k].min(), maximum=deleted[:,j,k].max()))


def verify(rows):
    original = pd.read_csv(z.ROOT/'results/tail_shape_rank.csv')
    original = original.query('tag=="act" and cut=="all" and width==6 and right=="mv_low"')
    for row in rows['secondary']:
        if row['sample'] == 'original' and row['area'] == 'joint' and row['mode'] == 'shape':
            ref = original[original.left == row['left']].iloc[0]
            np.testing.assert_allclose([row['statistic'], row['boot']], [ref.minimum, ref.boot_upper], atol=1.e-9)
    table = pd.DataFrame(rows['effects']).set_index(['sample','area','field','metric'])
    for item in rows['estimates']:
        def get(name):
            if name == 'none':
                return 0.
            return table.loc[item['sample'], item['area'], name, item['metric']].value
        expected = get(item['field']) - get(item['reference'])
        np.testing.assert_allclose(expected, item['value'], atol=3.e-10)


def run():
    d = a.fetch()
    b = s.fetch()
    rows = {k:[] for k in ['effects', 'test', 'secondary', 'estimates', 'coverage']}
    np.testing.assert_array_equal(d['blocks'], b['blocks'])
    levels = 2*d['blocks']
    for tag in ['original', *a.TAGS]:
        tab = b['act'][0] if tag == 'original' else d[tag][0]
        fields = s.A_NAMES if tag == 'original' else a.FIELDS
        for area in s.v.REGIONS:
            effects(levels, tab, fields, area, rows, tag)
            for grid in (t.m.GRIDS if tag=='both' and area=='joint' else [STD]):
                changes(levels, tab, fields, grid, area, rows, tag)
    verify(rows)
    for k, records in rows.items():
        a.write(k, records)
    print(pd.DataFrame(rows['test'])[:5][['mode','left','right','statistic','upper','boot',
                                         'upper_holm','boot_holm']].to_string(index=False))


if __name__ == '__main__':
    run()
