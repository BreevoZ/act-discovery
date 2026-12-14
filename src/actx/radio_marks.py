"""Z128. Cross-region transfer after conditioning on NVSS marks within a distance bin."""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import radio_marks_sums as a

t = a.t
MODELS = {
    # Extra radius splits, flux edges, second component flag, major-axis upper limit
    'joint': (False, [5, 10, 20], True, False),
    'flux': (False, [5, 10, 20], False, False),
    'multiple': (False, [], True, False),
    'radial': (True, [], False, False),
    'finer': (True, [5, 10, 20], True, False),
    'bright': (False, [5, 10, 20, 50], True, False),
    'shape': (False, [5, 10, 20], True, True),
    'fallback': (False, [5, 10], True, False),
    'none': (False, [], False, False)
}


@dataclass
class Result:
    obs: np.ndarray
    draws: np.ndarray
    loo: list
    mask: np.ndarray
    sizes: list


def table(data, items, label):
    """Retain exact distance bins for every tested threshold and the open-bin intercept."""
    fine, flux, number, flag = MODELS[label]
    edges = a.EDGES if fine else t.BINS
    dims = (len(flux) + 1, 1 + int(number), 1 + int(flag))
    k = int(np.prod(dims))
    raw = np.zeros((len(data.levels), 2, len(edges), k, 9))
    for j, (keys, values) in enumerate(items):
        use, groups, (r, f, multiple, limit) = a.membership(data, keys)
        binno = np.searchsorted(edges, a.EDGES[r])
        band = np.searchsorted(flux, np.r_[0., a.FLUX][f], side='right')
        mark = np.ravel_multi_index((band, number * multiple, flag * limit), dims)
        np.add.at(raw[:, j], (groups, binno, mark), values[use])
    n = raw[..., 0]
    sums = raw[..., 1:].reshape(n.shape + (2, 4))
    parent = t.Sample(data.levels, data.mass, np.concatenate([n.sum(axis=3), data.n[:, :, -1:]], axis=2),
        np.concatenate([sums.sum(axis=3), data.sums[:, :, -1:]], axis=2), edges)
    check = t.coarsen(parent, t.BINS)
    np.testing.assert_array_equal(check.n, data.n)
    np.testing.assert_allclose(check.sums, data.sums, atol=1.e-7, rtol=1.e-10)
    return parent, n, sums


def model(parent, n, sums):
    simple = t.model(parent)
    # The veto indicator is constant inside a distance bin. Split its exposure by
    # observed subgroup shares, including all zero-count cases.
    total = parent.n[:, :, :-1, None]
    frac = np.divide(n, total, out=np.zeros_like(n), where=total > 0.)
    expo = simple.exposure[..., None] * frac[:, :, None]
    den = n[:, 1]
    offset = parent.sums[:, 1, -1] / parent.n[:, 1, -1, None, None]
    field = sums[:, 1] - den[..., None, None] * offset[:, None, None]
    np.testing.assert_allclose(expo.sum(axis=4), simple.exposure, atol=1.e-10)
    np.testing.assert_allclose(field.sum(axis=2), simple.field, atol=1.e-8)
    return t.Model(parent.mass, simple.measured, expo.reshape(len(n), 2, len(t.TERMS), -1),
                   den.reshape(len(n), -1), field.reshape(len(n), -1, 2, 4))


def training(data, n, label, rows):
    fold = t.assignment(data.levels)[0]
    for i, name in enumerate(t.FOLDS[:2]):
        for j, pop in enumerate(t.h.POP[:2]):
            vals = n[fold == i, j].sum(axis=0)
            positive = vals[vals > 0.]
            rows['support'].append(dict(model=label, region=name, sample=pop, total=int(vals.sum()),
                    bins=vals.size, zeros=(vals == 0.).sum(), minimum=int(vals.min()),
                    min_positive=int(positive.min()), median=np.median(vals), maximum=int(vals.max())))


def one_fit(data, design, scale, reps=t.REPS):
    group = t.blocks(data, design, scale)
    sizes = [len(x.mass) for x in group]
    if min(sizes) < 4:
        raise ValueError('too few cells')
    ref = [t.total(x, np.ones((1, len(x.mass)))) for x in group]
    if any(np.any(x.count <= 0.) for x in ref):
        return None
    obs = t.evaluate(*ref)[0]
    loo = []
    for j, n in enumerate(sizes):
        terms = [t.total(x, np.ones((n, len(x.mass)))) for x in group]
        terms[j] = t.total(group[j], 1. - np.eye(n))
        if all((x.count > 0.).all() for x in terms):
            loo.append(t.evaluate(*terms))
    rng = np.random.default_rng(t.SEED)
    draws = np.full((reps,) + obs.shape, np.nan)
    valid = np.zeros(reps, bool)
    for i in range(0, reps, 400):
        r = min(400, reps - i)
        totals = [t.total(x, rng.multinomial(size, np.full(size, 1. / size), size=r))
                  for x, size in zip(group, sizes, strict=True)]
        ok = np.logical_and(*[(x.count > 0.).all(axis=1) for x in totals])
        valid[i:i+r] = ok
        if ok.any():
            draws[i + np.flatnonzero(ok)] = t.evaluate(*(t.Model(*(v[ok] for v in x)) for x in totals))
    return Result(obs, draws, loo, valid, sizes)


def compare(x, old):
    # Declaration order, first observed minus new, then new minus distance only.
    np.testing.assert_allclose(x[..., 0], old[..., 0], atol=1.e-10)
    effect = np.stack([x[..., 2], x[..., 1] - old[..., 1]], axis=-1)
    np.testing.assert_allclose(effect.sum(axis=-1), old[..., 2], atol=1.e-10)
    return effect


def report(label, scale, fit, old, rows):
    meta = dict(model=label, width=scale[0], offset=scale[1])
    if fit is None:
        rows['coverage'].append(dict(**meta, eligible=False, missing=t.REPS, all_deletions=False))
        return
    ok = fit.mask & old.mask
    reportable = np.mean(~ok) <= .01
    rows['coverage'].append(dict(**meta, eligible=reportable, missing=int((~ok).sum()),
                                 all_deletions=len(fit.loo) == 2))
    if not reportable:
        return
    obs = fit.obs
    change = compare(obs, old.obs)
    draws = fit.draws[ok]
    delta = compare(draws, old.draws[ok])
    errors = delta.std(axis=0, ddof=1)
    uncertainty = draws.std(axis=0, ddof=1)
    jk = None
    if len(fit.loo) == 2:
        jk = np.sqrt(sum((len(u) - 1) * np.var(compare(u, v), axis=0) for u, v in
                         zip(fit.loo, old.loo, strict=True)))
    # Two vetoes at fixed 2.1 arcmin with two dependent contrasts apiece.
    value = change[2, 2, 3:, 0].ravel()
    paired = delta[:, 2, 2, 3:, 0].reshape(len(delta), -1)
    stderr, q, low, high = t.simultaneous(value, paired)
    for j, term in enumerate(t.TERMS[3:]):
        for k, code in enumerate(['error', 'change']):
            i = j * 2 + k
            entry = 2, 2, 3 + j, 0
            rows['test'].append(dict(**meta, blocks1=fit.sizes[0], blocks2=fit.sizes[1],
                term=term, contrast=code, measured=obs[entry][0], baseline=old.obs[entry][1],
                predicted=obs[entry][1], pred_se=uncertainty[entry][1], value=value[i],
                se=stderr[i], jack=None if jk is None else jk[entry][k], critical=q,
                lo=low[i], hi=high[i], within=int(low[i] > -t.MARGIN and high[i] < t.MARGIN)))
    if scale != (6, 0):
        return
    print(label, 'missing', (~ok).sum(), 'level discrepancies and model changes', 1000. * value, flush=True)
    for i, fold in enumerate(t.FOLDS):
        for j, pop in enumerate(t.h.POP):
            for k, term in enumerate(t.TERMS):
                for l, layer in enumerate(t.m.LAYERS):
                    idx = i, j, k, l
                    rows['main'].append(dict(model=label, validation=fold, sample=pop,
                        term=term, layer=layer, measured=obs[idx][0], baseline=old.obs[idx][1],
                        predicted=obs[idx][1], pred_se=uncertainty[idx][1],
                        error=change[idx][0], se=errors[idx][0], change=change[idx][1],
                        change_se=errors[idx][1]))


def run():
    data, items = t.inputs(), a.combined()
    a.verify(data, items)
    rows = {k: [] for k in ['support', 'test', 'coverage', 'main']}
    base = t.model(data)
    check = model(*table(data, items, 'none'))
    for x, y in zip(base, check, strict=True):
        np.testing.assert_allclose(x, y, atol=1.e-7, rtol=1.e-10)
    configs = {}
    for label in MODELS:
        if label != 'none':
            parent, n, sums = table(data, items, label)
            training(data, n, label, rows)
            configs[label] = model(parent, n, sums)
            t.reproduce(parent, configs[label])
    previous = pd.read_csv(a.s.m.ROOT / 'results/radio_transport_test.csv')
    for scale in t.m.GRIDS:
        old = one_fit(data, base, scale)
        ref = previous[(previous.model == 'fine') & (previous.width == scale[0]) &
                       (previous.offset == scale[1])]
        np.testing.assert_allclose(old.obs[2, 2, :, 0, 1], ref.predicted, atol=1.e-12)
        np.testing.assert_allclose(old.draws[:, 2, 2, :, 0, 2].std(axis=0, ddof=1),
                                   ref.se, atol=1.e-12)
        need_fallback = False
        for label, design in configs.items():
            if label == 'fallback' and not need_fallback:
                continue
            if scale != (6, 0) and label not in ['joint', 'fallback']:
                continue
            fit = one_fit(data, design, scale)
            report(label, scale, fit, old, rows)
            if label == 'joint':
                need_fallback = not rows['coverage'][-1]['eligible']
            del fit
        del old
    for key, records in rows.items():
        a.write(key, records)
    print(pd.DataFrame(rows['coverage']).to_string(index=False))


if __name__ == '__main__':
    run()
