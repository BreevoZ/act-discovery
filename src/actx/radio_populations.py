"""Z129. Test radio selection model residuals at alternative DESI populations."""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import radio_populations_sums as p, radio_transport_audit as audit

m, a, t = p.m, p.a, p.t
SETS = [('triple', 'AIE', False, False), ('paired', 'AE', False, False),
        ('full', 'LE', False, False), ('overlap', 'AE', True, True),
        ('range', 'AE', False, True)]
FAMILY = {
    'three': ['triple_A', 'triple_I', 'triple_E', 'triple_A-I', 'triple_A-E'],
    'two': ['paired_A', 'paired_E', 'paired_A-E', 'overlap_A-E']}
FIELDS = ['observed', 'predicted', 'error']


@dataclass
class Trial:
    data: t.Sample
    model: t.Model
    names: list


def harmonic(arrays):
    counts = np.stack([x[..., 0].sum(axis=2) for x in arrays])
    tail = np.stack([x[:, :, -1, 0] for x in arrays])
    good = ((counts >= 20.) & (tail > 0.)).all(axis=0)
    weight = np.zeros_like(counts[0], dtype=float)
    weight[good] = len(arrays) / (1. / counts[:, good]).sum(axis=0)
    return weight


def summarize(raw, weight):
    """Direct measurements and profile coefficients before summing over redshift."""
    count = raw[..., 0]
    y = raw[..., 1:].reshape(count.shape + (2, 4))
    n = count.sum(axis=2)
    if np.any((weight > 0.) & ((n <= 0.) | (count[..., -1] <= 0.))):
        raise ValueError('invalid group')
    limits = np.r_[np.repeat(t.BINS, 8), np.inf]
    measured, exposure = [], []
    for j, edge in enumerate(audit.CUTS):
        keep = limits > edge
        total = count[..., keep].sum(axis=2)
        q = np.divide(weight, n, out=np.zeros_like(n), where=n > 0.)
        w = np.divide(weight, total, out=np.zeros_like(n), where=total > 0.)
        coeff = w[..., None] * keep - q[..., None]
        proc = (coeff * count)
        np.testing.assert_allclose(proc.sum(axis=2), 0., atol=1.e-9)
        measured.append(np.einsum('irb,irbf->if', coeff, y[..., (0 if j < 3 else 1), :]))
        exposure.append(proc[:, :, :-1].sum(axis=1))
    return tuple(np.einsum('kt,nti->nki', audit.MIX, np.stack(x, axis=1))
                 for x in [measured, exposure])


def bundle(data, items, rows):
    base, n, y = m.table(data, items, 'joint')
    original = m.model(base, n, y)
    all_items = {tag: [p.fetch(tag)] for tag in p.POPS}
    all_items['L'] = all_items['A'] + all_items['I']
    norm = len(base.mass)
    raw = np.zeros((norm, 1, p.NB, 9))
    raw[:, 0, :-1, 0] = n[:, 1].reshape(norm, -1)
    raw[:, 0, :-1, 1:] = y[:, 1].reshape(norm, -1, 8)
    raw[:, 0, -1, 0] = base.n[:, 1, -1]
    raw[:, 0, -1, 1:] = base.sums[:, 1, -1].reshape(norm, 8)
    for i, tab in enumerate([p.align(all_items['A'], base.levels), raw]):
        observed, coeff = summarize(tab, data.mass[:, None])
        np.testing.assert_allclose(observed, original.measured[:, i], atol=1.e-8, rtol=1.e-10)
        np.testing.assert_allclose(coeff, original.exposure[:, i], atol=1.e-9, rtol=1.e-10)
    names, weights, measured, exposure = [], [], [], []
    for label, labels, split, subset in SETS:
        targets = [p.align(all_items[tag], base.levels, split, subset) for tag in labels]
        wt = harmonic(targets)
        group = wt.sum(axis=1)
        keep = group > 0.
        block = base.levels // 2
        ncell = len(np.unique(block[keep]))
        wcell = t.s.r.combine(block[keep], group[keep])[1]
        folds = t.assignment(data.levels)[0]
        if any(len(np.unique(block[keep & (folds == j)])) < 3 for j in range(2)):
            raise ValueError('insufficient support for ' + label)
        ref = summarize(raw, group[:, None])
        stats = [summarize(x, wt) for x in targets]
        for k, tag in enumerate(labels):
            x = targets[k]
            obs, exp = stats[k]
            loc = label + '_' + tag
            names.append(loc)
            weights.append(group)
            measured.append(obs - ref[0])
            exposure.append(exp - ref[1])
            used = wt > 0.
            npos = x[..., 0].sum(axis=-1)
            props = x[..., 0][used] / npos[used, None]
            hit = 1. - props[:, -1]
            rows['support'].append(dict(design=label, pop=tag, regions=ncell,
                effective_cells=group.sum()**2 / (wcell @ wcell), groups=keep.sum(), strata=used.sum(),
                original=npos.sum(), n=npos[used].sum(), open=x[:, :, -1, 0][used].sum(),
                min_open=x[:, :, -1, 0][used].min(), random=raw[keep, 0, :, 0].sum(),
                min_count=npos[used].min(), mass=group.sum(), frac144=np.average(hit, weights=wt[used]),
                frac126=np.average(props[:, :72].sum(axis=1), weights=wt[used]),
                frac10=np.average(props[:, :16].sum(axis=1), weights=wt[used])))
        first = len(names) - len(labels)
        for k in range(1, len(labels)):
            # Galaxy-only differences must equal the paired reference differences.
            names.append(label + '_' + labels[0] + '-' + labels[k])
            weights.append(group)
            for collection, i in [(measured, 0), (exposure, 1)]:
                diff = stats[0][i] - stats[k][i]
                np.testing.assert_allclose(diff, collection[first] - collection[first + k], atol=1.e-9)
                collection.append(diff)
    model = t.Model(*(np.stack(x, axis=1) for x in [weights, measured, exposure]),
                    original.count, original.field)
    return Trial(base, model, names)


def select(block):
    """Primary 126 arcsec level change on standard y, preserving every training bin."""
    return t.Model(block.mass, block.measured[:, :, 4:5, :1], block.exposure[:, :, 4:5],
                   block.count, block.field[:, :, 1:, :1])


def predict(test, train, full):
    if (train.count <= 0.).any():
        raise ValueError('missing opposite region radio bin')
    profile = train.field / train.count[..., None, None]
    fields = t.TARGET if full else [0]
    return np.stack([np.einsum('dsb,dbf->dsf', test.exposure[:, :, i], profile[:, :, j])
                     for i, j in enumerate(fields)], axis=2)


def pair(first, second, full=True):
    def side(first, second):
        fitted = predict(first, second, full)
        return np.stack([first.measured, fitted, first.measured - fitted], axis=-1)
    x, y = side(first, second), side(second, first)
    u, v = first.mass, second.mass
    den = np.stack([u, v, u + v], axis=1)
    if (den <= 0.).any():
        raise ValueError('no held-out support')
    # draw, fold, population or population difference, term, layer, estimator
    return np.stack([x, y, x + y], axis=1) / den[..., None, None, None]


def resample(trial, scale, reps=t.REPS, seed=t.SEED):
    group = t.blocks(trial.data, trial.model, scale)
    sizes = [len(x.mass) for x in group]
    target = [np.count_nonzero(x.mass > 0., axis=0) for x in group]
    use_all = scale == (6, 0)
    if not use_all:
        group = [select(x) for x in group]
    obs = pair(*(t.total(x, np.ones((1, len(x.mass)))) for x in group), full=use_all)[0]
    loo = []
    if use_all:
        for j, size in enumerate(sizes):
            r = [t.total(x, np.ones((size, len(x.mass)))) for x in group]
            r[j] = t.total(group[j], 1. - np.eye(size))
            loo.append(pair(*r))
        group = [select(x) for x in group]
    keys = []
    for x in group:
        keys.append(np.unique((x.mass > 0.).T, axis=0))
    rng = np.random.default_rng(seed)
    kept = []
    for i in range(0, reps, 400):
        r = min(reps - i, 400)
        weights = [rng.multinomial(size, np.full(size, 1. / size), size=r) for size in sizes]
        mask = np.logical_and(*[(w @ k.T > 0.).all(axis=1) for w, k in zip(weights, keys, strict=True)])
        sub = [t.total(x, w[mask]) for x, w in zip(group, weights, strict=True)]
        values = pair(*sub, full=False)
        kept.append(values[:, 2, :, 0, 0])
    draws = np.concatenate(kept)
    if len(draws) < .99 * reps:
        raise ValueError('unsupported region in more than 1 percent of draws')
    return obs, draws, loo, target


def report(trial, scale, rows):
    obs, draws, loo, support = resample(trial, scale)
    labels = trial.names
    if loo:
        se = np.sqrt(sum((len(u) - 1.) * np.var(u, axis=0) for u in loo))
        low, high = np.concatenate(loo).min(axis=0), np.concatenate(loo).max(axis=0)
        for i, area in enumerate(t.FOLDS):
            for j, key in enumerate(labels):
                for k, field in enumerate(t.TERMS):
                    for r, layer in enumerate(t.m.LAYERS):
                        idx = i, j, k, r
                        rows['main'].append(dict(validation=area, label=key, term=field, layer=layer,
                            **dict(zip(FIELDS, obs[idx], strict=True)),
                            **dict(zip([x + '_se' for x in FIELDS], se[idx], strict=True)),
                            min_error=low[idx][-1], max_error=high[idx][-1]))
    centers = obs[2, :, -1, 0]
    for group, names in [*FAMILY.items(), ('union', FAMILY['three'] + FAMILY['two'])]:
        idx = [labels.index(k) for k in names]
        value = centers[idx, -1]
        err, threshold, lo, hi = t.simultaneous(value, draws[:, idx, -1])
        for j, k in enumerate(idx):
            rows['test'].append(dict(family=group, label=names[j], width=scale[0], offset=scale[1],
                blocks_1=support[0][k], blocks_2=support[1][k], draws=len(draws), critical=threshold,
                observed=centers[k, 0], predicted=centers[k, 1], error=value[j],
                se=err[j], lo=lo[j], hi=hi[j]))
    if scale == (6, 0):
        cov = np.cov(draws[..., -1], rowvar=False)
        for i, name in enumerate(labels):
            for j, other in enumerate(labels):
                rows['cov'].append(dict(left=name, right=other, covariance=cov[i, j]))


def run():
    rows = {k: [] for k in ['support', 'test', 'main', 'cov']}
    data = t.inputs()
    items = a.combined()
    p.verify(data, items)
    trial = bundle(data, items, rows)
    print(pd.DataFrame(rows['support']).to_string(index=False), flush=True)
    for scale in t.m.GRIDS:
        report(trial, scale, rows)
    for k, v in rows.items():
        p.write(k, v)
    print(pd.DataFrame(rows['test'][:9]).to_string(index=False))


if __name__ == '__main__':
    run()
