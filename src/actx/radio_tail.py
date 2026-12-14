"""Z134. Exclude large completeness weights and contrast fields on shared strata."""
import numpy as np
import pandas as pd

from . import radio_increment as v
from .radio_completeness_levels import fieller
from .compact import write_csv

c, z, t = v.c, v.z, v.t
MAIN = v.MAIN
LIMITS = [1., 2., 5.]
FAMILY = ['max2', 'max3', 'max4plus', 'survive2', 'survive3', 'survive4',
          'three_d21', 'three_d32', 'three_curve']
SEED = 64180


def write(key, rows):
    write_csv(z.ROOT / 'results' / ('radio_tail_' + key + '.csv'), pd.DataFrame(rows))


def collapse(h, w, x):
    if not (np.array_equal(w, np.rint(w)) and w.min() >= 1):
        raise ValueError('invalid count')
    length = int(w.max())
    size = h.max() + 1
    k = h * length + w.astype(int) - 1
    n = np.bincount(k, minlength=size*length).reshape(size, length)
    if (n.sum(axis=1) == 0).any():
        raise ValueError('empty stratum')
    total = v.reduce(k, x, size * length).reshape(size, length, -1)
    return n, total


def mean(x, w):
    return np.divide(x, w[..., None], out=np.zeros_like(x, dtype=float), where=w[..., None] > 0.)


def pairwise(count, fields, scale):
    """Unordered pair mass and contribution to the mean, by maximum C."""
    level = np.arange(1., 1. + count.shape[1])
    cent = mean(fields, count)
    den = count @ level
    if np.any(den <= 0.):
        raise ValueError('empty stratum')
    for j in range(1, len(level)):
        for i in range(j):
            k = np.flatnonzero((count[:, i] > 0) & (count[:, j] > 0))
            m = scale[k] * (j-i) * count[k, j] * count[k, i] / den[k]
            yield i+1, j+1, k, m, m[:, None] * (cent[k, j] - cent[k, i])


def exclusions(count, fields, scale, cap):
    level = np.arange(1., 1. + count.shape[1])
    n = count.sum(axis=1)
    # The three choices retain the original per-object weight or the stratum weight,
    # or replace only the C values and recompute their normalizations.
    for name in ['survive', 'restore', 'clip']:
        valid = level <= cap if name != 'clip' else level > 0
        coeff = level.clip(max=cap) * valid
        total = count @ valid.astype(float)
        norm = count @ coeff
        base = mean(fields[:, valid].sum(axis=1), total)
        w = mean(np.einsum('hkf,k->hf', fields, coeff), norm)
        mass = scale * (np.where(total > 0., n, 0.) if name == 'restore' else total)
        yield name+str(cap), mass, (w - base) * mass[:, None], total


def common(n, fields, scale, size, pool):
    if size > n.shape[1]:
        raise ValueError('absent class')
    a, y = n[:, :size].copy(), fields[:, :size].copy()
    if pool:
        a[:, -1] += n[:, size:].sum(axis=1)
        y[:, -1] += fields[:, size:].sum(axis=1)
    use = (a > 0).all(axis=1)
    mass = np.zeros(len(a))
    mass[use] = scale[use] * size / (1. / a[use]).sum(axis=1)
    return a, mass, mean(y, a)


def summarize(levels, cell, cap, info, h, per, raw, rows):
    y = raw[:, MAIN]
    x = np.column_stack([raw] + [np.clip(y, -w, w) for w in LIMITS])
    w = info['weight_comp']
    _, idx = np.unique(h, return_index=True)
    n, fields = collapse(h, w, x)
    nh = n.sum(axis=1)
    scale = per[idx]
    tile = np.minimum(info['ntile'][idx].astype(int), 4)
    band = np.floor(10.*info['z'][idx]).astype(int)
    np.testing.assert_array_equal(cell[idx][h], cell)
    np.testing.assert_allclose(scale[h], per)
    np.testing.assert_array_equal(cap[idx][h], cap)
    group = cell[idx]
    ncell = len(levels)
    fold = t.assignment(levels)[0]
    mass = nh * scale
    terms = {}

    def keep(name, wt, values):
        if name in terms or not np.isfinite(values).all() or (wt < 0).any() or wt.sum() <= 0.:
            raise ValueError(name)
        terms[name] = v.reduce(group, np.column_stack([wt, values]), ncell)

    linear = c.normalize(h, w) - 1.
    direct = (per*linear)[:, None]*x
    terms['direct'] = v.reduce(cell, np.column_stack([per, direct]), ncell)
    dev = x - mean(fields.sum(axis=1), nh)[h]
    hi = v.reduce(h, ((w >= 3)*per*linear)[:, None]*dev, len(mass))
    keep('centered', mass, hi)
    changes = np.zeros((3, len(n), x.shape[1]))
    q = np.zeros(len(n))
    for a, b, k, mov, dy in pairwise(n, fields, scale):
        changes[min(b-2, 2), k] += dy
        q[k] += mov
        for f, d in enumerate(dy.sum(axis=0) / mass.sum()):
            rows['pairs'].append(dict(a=a, b=b, **key(f), strata=len(k), cells=len(np.unique(group[k])),
                              moved=mov.sum()/mass.sum(), value=d))
    for name, part in zip(FAMILY[:3], changes, strict=True):
        keep(name, mass, part)
    keep('high', mass, changes[1:].sum(axis=0))
    np.testing.assert_allclose(sum(terms[k][:, 1:] for k in FAMILY[:3]),
                               terms['direct'][:, 1:], atol=2.e-8)
    np.testing.assert_allclose(terms['direct'][:, 0], terms['max2'][:, 0], atol=2.e-8)
    rows['selection'].append(dict(method='direct', positions=nh.sum(), strata=len(n),
               weight=mass.sum(), cells=(terms['direct'][:, 0] > 0.).sum(), affected=0,
               fraction=1., moved=q.sum()/mass.sum()))
    for limit in LIMITS:
        rows['selection'].append(dict(method='win'+str(int(limit)), positions=len(y), strata=len(n),
                weight=mass.sum(), cells=(terms['direct'][:, 0] > 0.).sum(),
                affected=(abs(y) > limit).sum(), fraction=per[abs(y) > limit].sum()/mass.sum(),
                moved=q.sum()/mass.sum()))
    for limit in [2, 3, 4]:
        for name, u, change, number in exclusions(n, fields, scale, limit):
            keep(name, u, change)
            rows['selection'].append(dict(method=name, positions=number.sum(), strata=(u > 0).sum(),
                 weight=u.sum(), cells=(terms[name][:, 0] > 0.).sum(),
                 affected=(w > limit).sum(), fraction=u.sum()/mass.sum()))
    for size, pool, tag in [(3, False, 'three'), (4, False, 'four'), (4, True, 'pool')]:
        a, m, f = common(n, fields, scale, size, pool)
        good = m > 0.
        for j in range(size):
            keep(tag+'_c'+str(j+1), m, m[:, None]*f[:, j])
            if j:
                keep(tag+'_d'+str(j+1)+str(j), m, m[:, None]*(f[:, j] - f[:, j-1]))
        keep(tag+'_curve', m, m[:, None]*(f[:, 2] - 2*f[:, 1] + f[:, 0]))
        for j, where in enumerate(v.REGIONS):
            region = (fold[group] == j) | (j == 2)
            for ti in [0, 1, 2, 3, 4]:
                for zi in [-1, *range(4, 11)]:
                    k = good & region & ((tile == ti) | (ti == 0)) & ((band == zi) | (zi < 0))
                    if not k.any():
                        continue
                    g = np.bincount(group[k], weights=m[k])
                    entries = {'n'+str(l+1): a[k, l].sum() for l in range(size)}
                    rows['support'].append(dict(method=tag, area=where, tile=ti, zbin=zi,
                        strata=k.sum(), cells=(g > 0).sum(), effective=g.sum()**2/(g@g),
                        weight=g.sum(), fraction=g.sum()/m.sum(), total=nh[k].sum(), **entries))
    return terms


def key(f):
    return dict(**v.unit(f if f < 12 else MAIN), limit=0. if f < 12 else LIMITS[f-12])

def ratios(rows, blocks, observed, deletions, draws, labels, meta):
    for name in ['high', 'centered', 'survive2', 'survive3', 'survive4']:
        k = [labels.index('direct'), labels.index(name)]
        parts = np.split(deletions[:, k], [len(blocks[0])])
        cov = sum((len(u)-1.) * np.cov(u.T, ddof=0) for u in parts)
        x, y = observed[k]
        kind, lo, hi = fieller(x, y, cov)
        a, b = draws[:, k].T
        use = (a != 0.)
        q = np.quantile(b[use] / a[use], [.025, .975])
        rows['ratios'].append(dict(**meta, numerator=name, denominator=x, value=y/x, kind=kind,
                             lo=lo, hi=hi, pct_lo=q[0], pct_hi=q[1], nonpositive=(a <= 0.).sum(),
                             varx=cov[0, 0], vary=cov[1, 1], covariance=cov[0, 1]))


def inference(levels, terms, rows):
    labels = list(terms)
    fold = t.assignment(levels)[0]
    arr = np.stack(list(terms.values()), axis=1)
    for j, area in enumerate(v.REGIONS):
        take = (fold == j) | (j == 2)
        x = arr * take[:, None, None]
        blocks = z.collapse(levels, (6, 0), x.reshape(len(x), -1), fold)
        def means(u):
            a = u.reshape(len(u), len(terms), -1)
            return v.ratio(a[:, :, 1:], a[:, :, :1])
        val, se, loo = z.leave(blocks, means)
        if not np.isfinite(loo).all():
            raise ValueError('no leave-out support')
        for i, name in enumerate(labels):
            for f in range(val.shape[1]):
                rows['effects'].append(dict(area=area, metric=name, **key(f), value=val[i, f],
                     se=se[i, f], minimum=loo[:, i, f].min(), maximum=loo[:, i, f].max()))
    test_idx = [labels.index(k) for k in FAMILY]
    raw = arr[..., [0, MAIN+1]].reshape(len(arr), -1)
    def estimates(x):
        sums = x.reshape(len(x), len(terms), 2)
        return v.ratio(sums[:, :, 1], sums[:, :, 0])
    for scale in t.m.GRIDS:
        parts = z.collapse(levels, scale, raw, fold)
        obs = estimates(sum(a.sum(axis=0) for a in parts)[None])[0]
        sims = estimates(z.boot(parts, seed=SEED))
        use = np.isfinite(sims[:, test_idx]).all(axis=1)
        meta = dict(width=scale[0], offset=scale[1], first=len(parts[0]), second=len(parts[1]),
                    draws=use.sum(), missing=(~use).sum(), usable=use.mean() >= .99)
        rows['coverage'].append(meta)
        if not meta['usable']:
            continue
        err, crit, lo, hi = t.simultaneous(obs[test_idx], sims[use][:, test_idx])
        for i, k in enumerate(test_idx):
            rows['test'].append(dict(**meta, metric=labels[k], value=obs[k], se=err[i],
                                             lo=lo[i], hi=hi[i], critical=crit))
        if scale == (6, 0):
            _, _, deleted = z.leave(parts, estimates)
            ratios(rows, parts, obs, deleted, sims[use], labels, meta)


def verify(rows):
    old = pd.read_csv(z.ROOT / 'results' / 'radio_increment_pieces.csv')
    old = old[old.kind == 'value']
    new = pd.DataFrame(rows['effects'])
    area = new[(new.limit == 0.) & new.metric.isin(['direct', 'centered'])]
    for row in area.itertuples():
        k = old[(old.field == row.field) & (old.radius == row.radius) & (old.area == row.area)]
        expect = k[k.number >= (1 if row.metric == 'direct' else 3)].value.sum()
        np.testing.assert_allclose(row.value, expect, atol=2.e-11)
    support = pd.read_csv(z.ROOT / 'results' / 'radio_increment_support.csv')
    for row in support[(support.tile == 'all') & (support.zbin == -1)].itertuples():
        ref = new[(new.area == row.area) & (new.limit == 0.) & (new.radius == 2.1) &
                  (new.field == 'y4') & (new.metric == 'clip3')].value.item()
        np.testing.assert_allclose(ref, row.clip_response/row.weight, atol=2.e-11)
    all_q = old[(old.area == 'joint') & (old.radius == 2.1) & (old.field == 'y4')].q.sum()
    np.testing.assert_allclose(all_q, support.query("tile == 'all' and area == 'joint' and zbin == -1").q.item())
    total = support.query("tile == 'all' and area == 'joint' and zbin == -1").extra.item()
    np.testing.assert_allclose(rows['selection'][0]['moved'], total, atol=1.e-12)


def run():
    levels, args = v.select()
    rows = {k: [] for k in ['selection', 'pairs', 'support', 'effects', 'coverage', 'test', 'ratios']}
    terms = summarize(levels, *args, rows)
    inference(levels, terms, rows)
    verify(rows)
    for k, result in rows.items():
        write(k, result)
    print(pd.DataFrame(rows['test'][:9])[['metric', 'value', 'se', 'lo', 'hi']].to_string(index=False))


if __name__ == '__main__':
    run()
