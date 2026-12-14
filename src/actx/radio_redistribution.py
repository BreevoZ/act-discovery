"""Z132. Contrast size per unit DESI completeness weight moved on the ACT sky."""
import numpy as np
import pandas as pd

from . import radio_completeness as j
from .compact import write_csv

c, z, t, p = j.c, j.z, j.t, j.p
MODES = ['comp', 'clip']
AREAS = ['region', 'depth', 'balanced']
PAIR = [('outer', 'middle'), ('shallow', 'deep'), ('outer', 'middle')]
OUTCOMES = p.d.MAPS + ['hit']
TYPES = ['A', 'E', 'R']
TERMS = ['weight', 'direct', 'reference', 'change', 'direct_per_weight', 'per_weight']
EFFECTS = ['difference', 'per_unit', 'quantity', 'association', 'transport', 'error',
           'direct_difference', 'direct_per_unit', 'reference_difference']
SEED = 2910609


def write(key, rows):
    write_csv(z.ROOT / 'results' / ('radio_redistribution_' + key + '.csv'), pd.DataFrame(rows))


def responses(table, diag):
    count = table[..., 0].sum(axis=-1)
    out = []
    for mode in MODES:
        k = c.MODES.index(mode)
        q = np.column_stack([a['moved'][k] for a in diag])
        q = j.normalize(q, -1, count[:, :, 0])
        y = table[..., 5:9].sum(axis=-2)
        hit = table[:, :, :, :72, 0].sum(axis=-1)
        f = j.normalize(np.concatenate([y, hit[..., None]], axis=-1), -1, count[..., None])
        out.append(np.concatenate([q[..., None], f[:, :, k] - f[:, :, 0]], axis=-1))
    return np.stack(out, axis=1)

def spatial(levels, mass, x):
    """Each row is an original cell with the two depth classes embedded."""
    if not np.array_equal(levels, np.unique(levels)) or (mass < 0.).any():
        raise ValueError('index or mass')
    cells, idx = np.unique(levels // 2, return_inverse=True)
    dep = levels % 2
    raw = np.zeros((len(cells), 2, 1 + x[0].size))
    raw[idx, dep, 0] = 1.
    raw[idx, dep, 1:] = x.reshape(len(x), -1)
    w = np.zeros((len(cells), 2))
    w[idx, dep] = mass
    h = harmonic(w[:, 0], w[:, 1])
    # Two parallel totals, ordinary masses and cells with both depths.
    values = np.stack([raw * w[..., None], raw * h[:, None, None]], axis=1)
    return 2 * cells, values.reshape(len(cells), -1), w, h


def harmonic(x, y):
    return j.normalize(2.*x*y, -1, x+y)


def supported(a, b):
    u, v = [x.reshape(len(x), 2, 2, -1) for x in (a, b)]
    return ((u[:, 0, :, 0] > 0.).all(axis=1) & (v[:, 0, :, 0] > 0.).all(axis=1) &
            ((u[:, 1, 0, 0] + v[:, 1, 0, 0]) > 0.))


def arms(mid, outer):
    """Retain each draw's realized depth composition when recomputing standardization."""
    if not supported(mid, outer).all():
        raise ValueError('missing arm')
    n = len(mid)
    x = np.stack([outer, mid], axis=1).reshape(n, 2, 2, 2, -1)
    regional = x[:, :, 0].sum(axis=2)
    matched = x[:, :, 1].sum(axis=1)
    ordinary = x[:, :, 0, :, 0]
    h = harmonic(ordinary[:, 0], ordinary[:, 1])
    balanced = np.einsum('nrd, nrdk->nrk', h[:, None, :] / ordinary, x[:, :, 0])
    np.testing.assert_allclose(matched[:, 0, 0], matched[:, 1, 0], rtol=1.e-10)
    np.testing.assert_allclose(balanced[:, 0, 0], balanced[:, 1, 0], rtol=1.e-10)
    sums = np.stack([regional, matched, balanced], axis=1)
    return sums[..., 1:] / sums[..., :1]


def split(x):
    """Input draw, comparison, arm, mode, tracer, field incl Q."""
    q = x[..., 0]
    if (q <= 0.).any() or not np.isfinite(x).all():
        raise ValueError('no movement')
    direct = x[..., 1:]
    ref = np.broadcast_to(direct[..., 2:3, :], direct.shape)
    delta = direct - ref
    w = np.broadcast_to(q[..., None], delta.shape)
    rate = delta / w
    direct_rate = direct / w
    levels = np.stack([w, direct, ref, delta, direct_rate, rate], axis=-1)

    def diff(v):
        return v[:, :, 0] - v[:, :, 1]
    volume = diff(w) * rate.mean(axis=2)
    slope = w.mean(axis=2) * diff(rate)
    prediction = w[:, :, 0] * rate[:, :, 1]
    error = delta[:, :, 0] - prediction
    np.testing.assert_allclose(volume + slope, diff(delta), atol=1.e-12)
    np.testing.assert_allclose(error, w[:, :, 0] * diff(rate), atol=1.e-12)
    effects = np.stack([diff(delta), diff(rate), volume, slope, prediction, error,
                        diff(direct), diff(direct_rate), diff(ref)], axis=-1)
    return levels, effects

def evaluate(mid, outer):
    x = arms(mid, outer)
    return split(x.reshape(len(x), 3, 2, len(MODES), len(TYPES), 1 + len(OUTCOMES)))


def primary(effects):
    """Draw, comparison, mode, tracer, field, statistic."""
    return effects[:, :, 0, :2, 0, :2].reshape(len(effects), -1)


def observed(blocks):
    totals = [g.sum(axis=0, keepdims=True) for g in blocks]
    center = evaluate(*totals)
    deleted = []
    for k, block in enumerate(blocks):
        args = [np.broadcast_to(v, block.shape) for v in totals]
        args[k] = totals[k] - block
        deleted.append(evaluate(*args))
    out = []
    for i, v in enumerate(center):
        cat = np.concatenate([g[i] for g in deleted])
        se = np.sqrt(sum((len(g[i])-1.)*g[i].var(axis=0) for g in deleted))
        out.append((v[0], se, cat.min(axis=0), cat.max(axis=0)))
    return out


def contrast(blocks, center, scale, rows):
    rng = np.random.default_rng(SEED)
    chunks = []
    for k in range(0, t.REPS, 300):
        n = min(t.REPS-k, 300)
        raw = [rng.multinomial(len(g), np.full(len(g), 1. / len(g)), size=n) @ g for g in blocks]
        valid = supported(*raw)
        if valid.any():
            _, effects = evaluate(*(v[valid] for v in raw))
            chunks.append(primary(effects))
    size = sum(map(len, chunks))
    reportable = size >= .99*t.REPS
    row = dict(width=scale[0], offset=scale[1], first=len(blocks[0]), second=len(blocks[1]),
               draws=size, missing=t.REPS - size, usable=reportable)
    rows['coverage'].append(row)
    if not reportable:
        return
    draws = np.concatenate(chunks)
    values = primary(center[None])[0]
    se, crit, lo, hi = t.simultaneous(values, draws)
    labels = [(area, pop, metric) for area in AREAS for pop in TYPES[:2] for metric in EFFECTS[:2]]
    for k, (area, pop, metric) in enumerate(labels):
        rows['test'].append(dict(**row, comparison=area, pop=pop, metric=metric, critical=crit,
                           value=values[k], se=se[k], lo=lo[k], hi=hi[k]))


def record(levels, effects, rows):
    for i, comp in enumerate(AREAS):
        for k, mode in enumerate(MODES):
            for j0, pop in enumerate(TYPES):
                for f, field in enumerate(OUTCOMES):
                    key = dict(comparison=comp, pop=pop, weights=mode, field=field)
                    for ia, name in enumerate(PAIR[i]):
                        loc = i, ia, k, j0, f
                        vals, se, lo, hi = [x[loc] for x in levels]
                        rows['levels'].append(dict(**key, arm=name, **dict(zip(TERMS, vals, strict=True)),
                             **dict(zip([u+'_se' for u in TERMS], se, strict=True))))
                    if pop != 'R':
                        for j1, effect in enumerate(EFFECTS):
                            loc = i, k, j0, f, j1
                            val, se, lo, hi = [x[loc] for x in effects]
                            rows['effects'].append(dict(**key, metric=effect, value=val, se=se,
                                                       minimum=lo, maximum=hi))


def verify(rows):
    old = pd.read_csv(z.ROOT / 'results' / 'radio_completeness_field.csv')
    x = old.query("field == 'F21' and step == 'before' and depth == 'all'")
    for row in rows['levels']:
        if row['comparison'] != 'region' or row['field'] == 'hit':
            continue
        key = x[(x.weights == row['weights']) & (x.area == row['arm'] + '_ra') & (x.layer == row['field'])]
        direct, = key[key.contrast == row['pop']].measured
        reference, = key[key.contrast == 'R'].measured
        np.testing.assert_allclose([direct, reference], [row['direct'], row['reference']],
                                   atol=1.e-11, rtol=1.e-10)
    old = pd.read_csv(z.ROOT / 'results' / 'radio_completeness_support.csv')
    for r in old[old.weights.isin(MODES)].itertuples():
        pos = [row for row in rows['support'] if row['pop'] == r.pop and row['weights'] == r.weights]
        np.testing.assert_allclose(pos[0]['global_moved'], r.moved, atol=1.e-11, rtol=0.)


def run():
    data = t.inputs()
    raw, diag = c.arrays(data)
    mass = z.prepare(data, 'paired', 'A', False, False).mass
    x = responses(raw, diag)
    levels, values, w, h = spatial(data.levels, mass, x)
    rows = {k: [] for k in ['support', 'coverage', 'levels', 'effects', 'test']}
    fold = t.assignment(levels)[0]
    for k, mode in enumerate(MODES):
        for i, pop in enumerate(TYPES):
            q = x[:, k, i, 0]
            for j0, area in enumerate(t.FOLDS[:2]):
                use = fold == j0
                for r, name in enumerate(['shallow', 'deep']):
                    tmp = w[use, r]
                    rows['support'].append(dict(weights=mode, pop=pop, area=area, depth=name,
                        cells=(tmp > 0.).sum(), both=(h[use] > 0.).sum(), mass=tmp.sum(),
                        common=h[use].sum(), global_moved=np.average(q, weights=mass),
                        no_motion=((q == 0.) & (mass > 0.)).sum()))
    for scale in t.m.GRIDS:
        blocks = z.collapse(levels, scale, values, fold)
        if scale == (6, 0):
            estimates, effects = observed(blocks)
            record(estimates, effects, rows)
        contrast(blocks, effects[0], scale, rows)
    verify(rows)
    for key, result in rows.items():
        write(key, result)
    print(pd.DataFrame(rows['test'][:12]).to_string(index=False))


if __name__ == '__main__':
    run()
