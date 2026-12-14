"""Z131. Cross-regional microwave predictions for local DESI completeness changes."""
from dataclasses import dataclass

import numpy as np
import pandas as pd
from . import radio_completeness_sums as c

p, z, t = c.p, c.z, c.t
OBS = ['aperture', 'F21']
STEPS = ['before', 'after', 'veto']
REGIMES = c.MODES[1:]
METHODS = ['measured', 'predicted', 'error']
KEYS = ['incidence', 'field', 'error', 'veto']
KEEP = np.r_[np.repeat(t.BINS, 8), np.inf] > 126.
SEED = 33161151


@dataclass
class Change:
    mass: np.ndarray
    hit: np.ndarray
    field: np.ndarray
    exposure: np.ndarray
    count: np.ndarray
    centered: np.ndarray

def normalize(x, axis, den=None):
    denom = x.sum(axis=axis, keepdims=True) if den is None else den
    return np.divide(x, denom, out=np.zeros_like(x, dtype=float), where=denom > 0.)


def compute(raw, mass):
    """Exposure differences use the actual mixture in each survivor set."""
    n = raw[..., 0]
    values = raw[..., 1:]
    deltas, exposures, counts = [], [], []
    for mask in [np.ones_like(KEEP), KEEP]:
        total = n[..., mask].sum(axis=-1)
        if (total[mass > 0.] <= 0.).any():
            raise ValueError('empty retained sample')
        frac = normalize(n * mask, -1)
        y = normalize(values[..., mask, :].sum(axis=-2), -1, total[..., None])
        counts.append(total)
        deltas.append(y[:, :, 1:] - y[:, :, :1])
        exp = frac[:, :, 1:] - frac[:, :, :1]
        np.testing.assert_allclose(exp.sum(axis=-1), 0., atol=2.e-12)
        exposures.append(exp[..., :-1])
        # Independently express the change via the centred field and extra mass.
        scale = normalize(total[:, :, 1:], 2, total[:, :, :1])
        diff = n[:, :, 1:] - n[:, :, :1] * scale[..., None]
        delta_y = values[:, :, 1:] - values[:, :, :1] * scale[..., None, None]
        numerator = delta_y - diff[..., None] * y[:, :, :1, None, :]
        check = normalize(numerator[..., mask, :].sum(axis=-2), -1, total[:, :, 1:, None])
        np.testing.assert_allclose(check, deltas[-1], rtol=1.e-10, atol=1.e-11)
    frac = 1. - normalize(counts[1], -1, counts[0])
    hit = frac[:, :, 1:] - frac[:, :, :1]
    np.testing.assert_allclose(hit, exposures[0][..., :72].sum(axis=-1), atol=1.e-12)
    # Training profile uses only original unweighted R, even in unused target cells.
    count = n[:, 2, 0, :-1]
    if np.any(n[:, 2, 0, -1] <= 0.):
        raise ValueError('missing random intercept')
    tail = values[:, 2, 0, -1] / n[:, 2, 0, -1, None]
    centered = values[:, 2, 0, :-1] - count[..., None] * tail[:, None]
    return Change(mass, hit, np.stack(deltas, axis=3), np.stack(exposures, axis=3),
                  count, centered)


def support(levels, raw, data, diag):
    """Weight diagnostics in the actual common footprint, before radio removal."""
    group = data.mass > 0.
    rows = []
    for k, label in enumerate(z.LABELS[:3]):
        n = raw[group, k, :, :, 0].sum(axis=-1)
        modes = diag[k]
        count = n[:, 0].sum()
        groups, unique, varied, tail, comp, redshift, multi = modes['support'][group].sum(axis=0)
        for i, mode in enumerate(c.MODES):
            w = data.mass[group] / data.mass.sum()
            sq = modes['sq'][i, group]
            mean = n[:, i] / n[:, 0]
            moved = modes['moved'][i, group] / n[:, 0] if i < len(c.MODES)-1 else None
            rows.append(dict(pop=label, weights=mode, n=count, cells=len(np.unique(levels[group] // 2)),
                strata=round(groups), singleton=unique, varying=varied, above_one=multi, above_three=tail,
                mean_comp=comp/count, redshift=redshift/count,
                moved=np.nan if moved is None else w @ moved,
                peak_ratio=np.max(modes['peak'][i, group] / mean),
                effective=1. / np.sum(sq * (w / n[:, i])**2)))
    return rows


def pooled(trial, levels, use):
    """Spatial deletion totals. Profile fitting remains independent of target masks."""
    w = trial.mass * use
    n = len(w)
    A = []
    for part in (trial.hit, trial.field, trial.exposure):
        A.append(w[:, None] * part.reshape(n, -1))
    values = np.column_stack([w, *A, trial.count, trial.centered.reshape(n, -1)])
    blocks = z.collapse(levels, (6, 0), values)
    return blocks


def unpack(x):
    n = len(x)
    cursor = 0
    def read(*shape):
        nonlocal cursor
        end = cursor + int(np.prod(shape))
        out = x[:, cursor:end].reshape((n,) + shape)
        cursor = end
        return out
    p0, r = 3, len(REGIMES)
    data = Change(read(), read(p0, r), read(p0, r, 2, 8), read(p0, r, 2, 80),
                  read(80), read(80, 8))
    if cursor != x.shape[1]:
        raise ValueError('packed array')
    return data


def add_veto(x):
    return np.concatenate([x, x[..., 1:2, :] - x[..., :1, :]], axis=-2)


def all_outputs(a, b):
    """Return the two validation areas and the joint ratio of their totals."""
    a, b = unpack(a), unpack(b)
    if (a.count <= 0.).any() or (b.count <= 0.).any():
        raise ValueError('unrepresented radio bin')

    def one(held, train):
        forecast = np.einsum('nhrjb,nbf->nhrjf', held.exposure,
                             train.centered / train.count[..., None])
        actual = add_veto(held.field)
        forecast = add_veto(forecast)
        return np.stack([actual, forecast, actual - forecast], axis=-1)

    def rate(fields):
        den = np.stack([a.mass, b.mass, a.mass + b.mass], axis=1)
        if (den <= 0.).any():
            raise ValueError('empty region')
        combined = np.stack([*fields, fields[0] + fields[1]], axis=1)
        full = np.einsum('ij,naj...->nai...', z.ROLE, combined)
        return full / den.reshape(den.shape + (1,) * (full.ndim-2))

    hit = rate([a.hit, b.hit])
    outcomes = rate([one(a, b), one(b, a)])
    return np.concatenate([hit.reshape(len(hit), -1), outcomes.reshape(len(hit), -1)], axis=1)


def decode(v):
    shape = (3, len(z.LABELS), len(REGIMES))
    k = int(np.prod(shape))
    return v[:k].reshape(shape), v[k:].reshape(shape + (3, 2, 4, 3))

def deletions(blocks):
    total = [x.sum(axis=0, keepdims=True) for x in blocks]
    obs = all_outputs(*total)[0]
    loo = []
    for j, block in enumerate(blocks):
        other = [np.broadcast_to(x, block.shape) for x in total]
        other[j] = total[j] - block
        loo.append(all_outputs(*other))
    se = np.sqrt(sum((len(u) - 1.) * u.var(axis=0) for u in loo))
    full = np.concatenate(loo)
    return [decode(v) for v in (obs, se, full.min(axis=0), full.max(axis=0))]


def compact(data):
    """Store only two population differences and a single field for large resamples."""
    w = data.mass
    def pair(x):
        return (x[:, :2] - x[:, 2:3]) * w.reshape((len(w),) + (1,) * (x.ndim - 1))
    measured = pair(data.field[:, :, 0, :, 4])
    return np.column_stack([w, pair(data.hit[:, :, 0]), measured[:, :, 0],
           measured[:, :, 1] - measured[:, :, 0],
           pair(data.exposure[:, :, 0, 0]).reshape(len(w), -1), data.count, data.centered[:, :, 4]])


def primary(a, b):
    def predict(held, train):
        den = train[:, 167:247]
        if np.any(den <= 0.):
            raise ValueError('unsupported class')
        return np.einsum('npb,nb->np', held[:, 7:167].reshape(len(held), 2, 80),
                         train[:, 247:] / den)
    total = a[:, :7] + b[:, :7]
    err = total[:, 3:5] - predict(a, b) - predict(b, a)
    result = np.stack([total[:, 1:3], total[:, 3:5], err, total[:, 5:7]], axis=-1)
    return (result / total[:, :1, None]).reshape(len(a), -1)


def covered(total):
    if any(x.shape[1] != 327 for x in total):
        raise ValueError('packed model')
    return np.logical_and(*[(x[:, 167:247] > 0.).all(axis=1) for x in total])


def tests(trial, levels, observed, coverage, seed=SEED, grids=None):
    hit, y = observed
    full = y[2, 3:5, 0, :, 1, 0]
    truth = np.column_stack([hit[2, 3:5, 0], full[:, 0, 0], full[:, 0, 2], full[:, 2, 0]]).ravel()
    packed = compact(trial)
    rows = []
    for scale in (t.m.GRIDS if grids is None else grids):
        blocks = z.collapse(levels, scale, packed)
        value = primary(*(g.sum(axis=0, keepdims=True) for g in blocks))[0]
        np.testing.assert_allclose(value, truth, atol=1.e-11, rtol=1.e-10)
        rng = np.random.default_rng(seed)
        parts = []
        missed = np.zeros((2, 80), dtype=int)
        for i in range(0, t.REPS, 400):
            size = min(t.REPS - i, 400)
            total = [rng.multinomial(len(x), np.full(len(x), 1. / len(x)), size=size) @ x for x in blocks]
            good = covered(total)
            for k, mat in enumerate(total):
                missed[k] += (mat[:, 167:247] <= 0.).sum(axis=0)
            if good.any():
                parts.append(primary(*(x[good] for x in total)))
        valid = sum(map(len, parts))
        for k, x in enumerate(blocks):
            support = (x[:, 167:247] > 0.).sum(axis=0)
            for j in range(80):
                coverage.append(dict(seed=seed, width=scale[0], offset=scale[1], region=t.FOLDS[k],
                    blocks=len(x), channel=j, edge=t.BINS[j // 8], flux_bin=(j // 2) % 4,
                    multiple=j % 2, support=support[j], missing=missed[k, j], valid=valid,
                    excluded=t.REPS-valid))
        if valid < .99 * t.REPS:
            continue
        draws = np.concatenate(parts)
        se, q, lo, hi = t.simultaneous(value, draws)
        for j, (tag, metric) in enumerate((k, s) for k in z.LABELS[3:5] for s in KEYS):
            rows.append(dict(width=scale[0], offset=scale[1], blocks=sum(map(len, blocks)), draws=len(draws),
                 contrast=tag, metric=metric, critical=q, value=value[j], se=se[j], lo=lo[j], hi=hi[j]))
    return rows

def run():
    data = t.inputs()
    table, diag = c.arrays(data)
    c.verify(data, table)
    mass = z.prepare(data, 'paired', 'A', False, False).mass
    trial = compute(table, mass)
    detail, hit = [], []
    supp = support(data.levels, table, trial, diag)
    for depth, use in [('all', mass > 0.), ('shallow', data.levels % 2 == 0), ('deep', data.levels % 2 == 1)]:
        calc = deletions(pooled(trial, data.levels, use))
        if depth == 'all':
            coverage = []
            resamples = tests(trial, data.levels, calc[0], coverage)
            check = tests(trial, data.levels, calc[0], coverage, t.SEED, [(24, 12)])
        for j, area in enumerate(t.FOLDS):
            if depth != 'all' and area != 'joint':
                continue
            for k, tracer in enumerate(z.LABELS):
                for l, mode in enumerate(REGIMES):
                    key = dict(depth=depth, area=area, contrast=tracer, weights=mode)
                    value, se, lo, hi = [r[0][j, k, l] for r in calc]
                    hit.append(dict(**key, value=value, se=se, minimum=lo, maximum=hi))
                    for u, step in enumerate(STEPS):
                        for v, field in enumerate(OBS):
                            for f, layer in enumerate(p.d.MAPS):
                                val, err, ymin, ymax = [r[1][j, k, l, u, v, f] for r in calc]
                                detail.append(dict(**key, step=step, field=field, layer=layer,
                                     **dict(zip(METHODS, val, strict=True)),
                                     **dict(zip([m + '_se' for m in METHODS], err, strict=True)),
                                     min_error=ymin[-1], max_error=ymax[-1]))
    for name, rows in [('support', supp), ('hit', hit), ('field', detail), ('test', resamples),
                       ('coverage', coverage), ('seed', check)]:
        c.write(name, rows)
    print(pd.DataFrame(resamples[:8]).to_string(index=False))


if __name__ == '__main__':
    run()
