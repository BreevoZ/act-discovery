"""Z130. Weighted nearest-NVSS incidence and conditional hazards by DESI tracer."""
from dataclasses import dataclass
import numpy as np
import pandas as pd

from . import radio_populations as h
from .compact import write_csv

p, t = h.p, h.t
RADII = t.BINS
PRIMARY = [10, 60, 126]
LABELS = ['A', 'E', 'R', 'A-R', 'E-R', 'A-E']
ROLE = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.],
                 [1., 0., -1.], [0., 1., -1.], [1., -1., 0.]])
SEED = 74023625
ROOT = p.s.m.ROOT


def write(key, rows):
    write_csv(ROOT / 'results' / ('radio_incidence_' + key + '.csv'), pd.DataFrame(rows))


@dataclass
class Design:
    name: str
    levels: np.ndarray
    mass: np.ndarray
    band: np.ndarray
    conditional: np.ndarray


def hazard(prob):
    """Probability in each finite nearest bin, given no closer catalogue entry."""
    remain = 1. - np.cumsum(prob, axis=-1) + prob
    if np.any(remain <= 0.) or np.any(prob < 0.) or np.any(prob.sum(axis=-1) >= 1.):
        raise ValueError('empty open category')
    value = prob / remain
    np.testing.assert_allclose(np.cumprod(1. - value, axis=-1), 1. - prob.cumsum(axis=-1), atol=1.e-12)
    return value


def prepare(data, label, active, narrow, subset):
    a = p.align([p.fetch(k) for k in active], data.levels, narrow, subset)
    e = p.align([p.fetch('E')], data.levels, narrow, subset)
    mass = h.harmonic([a, e])
    counts = []
    for raw in [a, e]:
        n = raw[..., 0]
        band = n[..., :-1].reshape(n.shape[:2] + (len(RADII), 8)).sum(axis=-1)
        total = n.sum(axis=-1)
        counts.append(np.divide(band, total[..., None], out=np.zeros_like(band),
                                where=mass[..., None] > 0.))
    ref = data.n[:, 1, :-1] / data.n[:, 1].sum(axis=-1)[:, None]
    counts.append(np.broadcast_to(ref[:, None], counts[0].shape))
    rates = np.stack(counts, axis=2)
    w = mass[..., None, None]
    return Design(label, data.levels, mass.sum(axis=1), (w * rates).sum(axis=1),
                  (w * hazard(rates)).sum(axis=1))

def collapse(levels, scale, values, fold=None):
    """Aggregate joint sums within each region, retaining zero-target training cells."""
    if fold is None:
        fold = t.assignment(levels)[0]
    keys = t.c.g.r.region(levels // 2, *scale)
    return [p.s.r.combine(keys[fold == j], values[fold == j])[1] for j in range(2)]


def boot(blocks, reps=t.REPS, seed=SEED):
    """Sums for paired draws. Preserve the sky partition in all numerators."""
    rng = np.random.default_rng(seed)
    result = np.empty((reps, blocks[0].shape[1]))
    for i in range(0, reps, 500):
        v = result[i:i+500]
        v.fill(0.)
        for x in blocks:
            n = len(x)
            v += rng.multinomial(n, np.full(n, 1. / n), size=len(v)) @ x
    return result


def leave(blocks, estimate):
    total = np.sum([x.sum(axis=0) for x in blocks], axis=0)
    val = estimate(total[None])[0]
    deletions = [estimate(total - x) for x in blocks]
    variance = sum((len(v) - 1.) * v.var(axis=0) for v in deletions)
    return val, np.sqrt(variance), np.concatenate(deletions)


def summary(design, select):
    x = np.column_stack([design.mass, design.band.reshape(len(select), -1),
                         design.conditional.reshape(len(select), -1)])
    return x * select[:, None]


def estimate(x):
    """All, nearest bin, hazard of pooled rates and mean of within-stratum hazards."""
    if (x[:, 0] <= 0.).any():
        raise ValueError('unrepresented target')
    rates = (x[:, 1:] / x[:, :1]).reshape(len(x), 2, 3, -1)
    band, local = rates[:, 0], rates[:, 1]
    terms = np.stack([band.cumsum(axis=-1), band, hazard(band), local], axis=1)
    return np.einsum('rs,dksb->dkrb', ROLE, terms)


def test(design, rows):
    data = summary(design, np.ones(len(design.levels)))
    indices = np.searchsorted(RADII, PRIMARY)
    np.testing.assert_array_equal(RADII[indices], PRIMARY)
    diff = design.band[:, :2] - design.band[:, 2:]
    selected = diff.cumsum(axis=-1)[:, :, indices]
    columns = np.column_stack([data[:, 0], selected.reshape(len(data), -1)])
    val = columns.sum(axis=0)
    value = val[1:] / val[0]
    prev = estimate(data.sum(axis=0, keepdims=True))[0, 0, 3:5][:, indices]
    np.testing.assert_allclose(value, prev.ravel(), atol=1.e-14)
    for scale in t.m.GRIDS:
        blocks = collapse(design.levels, scale, columns)
        sim = boot(blocks)
        draws = sim[:, 1:] / sim[:, :1]
        err, q, lo, hi = t.simultaneous(value, draws)
        for k, (pop, r) in enumerate((pop, r) for pop in LABELS[3:5] for r in PRIMARY):
            rows.append(dict(width=scale[0], offset=scale[1], contrast=pop, radius=r,
                  regions=sum(map(len, blocks)), draws=len(draws), critical=q, value=value[k],
                  se=err[k], lo=lo[k], hi=hi[k]))


def describe(design, rows):
    fold = t.assignment(design.levels)[0]
    for area, mask in [('all', fold >= 0), ('middle', fold == 0), ('outer', fold == 1),
                       ('shallow', design.levels % 2 == 0), ('deep', design.levels % 2 == 1)]:
        data = summary(design, mask)
        blocks = collapse(design.levels, (6, 0), data, fold)
        val, err, loo = leave(blocks, estimate)
        for i, stat in enumerate(['cumulative', 'nearest', 'pooled', 'local']):
            for j, tag in enumerate(LABELS):
                for k, edge in enumerate(RADII):
                    rows.append(dict(design=design.name, area=area, metric=stat,
                        contrast=tag, radius=edge, groups=(data[:, 0] > 0.).sum(),
                        mass=data[:, 0].sum(), value=val[i, j, k], se=err[i, j, k],
                        minimum=loo[:, i, j, k].min(), maximum=loo[:, i, j, k].max()))


def run():
    data = t.inputs()
    tests, rows = [], []
    for label, active, narrow, subset in [('paired', 'A', False, False), ('full', 'AI', False, False),
                                          ('overlap', 'A', True, True)]:
        design = prepare(data, label, active, narrow, subset)
        describe(design, rows)
        if label == 'paired':
            test(design, tests)
    prev = pd.read_csv(ROOT / 'results' / 'radio_populations_support.csv')
    tab = pd.DataFrame(rows).query("area == 'all' and metric == 'cumulative'")
    for row in prev.query("design in ['paired','full','overlap']").itertuples():
        tracer = row.pop.replace('L', 'A')
        sub = tab[(tab.design == row.design) & (tab.contrast == tracer)].set_index('radius')
        np.testing.assert_allclose(sub.loc[[10, 126, 144], 'value'],
                                   [row.frac10, row.frac126, row.frac144], atol=1.e-11, rtol=0.)
    write('test', tests)
    write('profile', rows)
    print(pd.DataFrame(tests[:6]).to_string(index=False))


if __name__ == '__main__':
    run()
