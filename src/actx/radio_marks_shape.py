"""Z128b. Distinguish zero target support from missing profiles and audit predictions."""
import numpy as np
import pandas as pd

from . import radio_marks as m, radio_transport_audit as direct

t, a = m.t, m.a
SHAPE = ['limit_only', 'flux_limit', 'joint_limit']


def narrow(n, sums, label):
    """Start from 4 flux by 2 multiplicity by 2 extension-flag classes."""
    axes = {'limit_only': (3, 4), 'flux_limit': (4,), 'joint_limit': ()}[label]

    def pool(x):
        y = x.reshape(x.shape[:3] + (4, 2, 2) + x.shape[4:]).sum(axis=axes)
        return y.reshape(x.shape[:3] + (-1,) + x.shape[4:])
    return pool(n), pool(sums)


def restrict(data, n, sums):
    """Only discard columns that multiply zero for every observed population and region."""
    result = m.model(data, n, sums)
    active = n.sum(axis=(0, 1)).ravel() > 0.
    np.testing.assert_array_equal(result.exposure[..., ~active], 0.)
    np.testing.assert_array_equal(result.field[:, ~active], 0.)
    np.testing.assert_array_equal(result.count[:, ~active], 0.)
    return t.Model(result.mass, result.measured, result.exposure[..., active],
                   result.count[:, active], result.field[:, active]), active


def support(data, n, rows):
    fold = t.assignment(data.levels)[0]
    for i, name in enumerate(t.FOLDS[:2]):
        for j, pop in enumerate(t.h.POP[:2]):
            vals = n[fold == i, j].sum(axis=0).reshape(10, 4, 2, 2)
            for r, f, b, flag in np.ndindex(vals.shape):
                rows['categories'].append(dict(region=name, sample=pop, edge=t.BINS[r],
                     lower=[0, 5, 10, 20][f], multiple=b, limit=flag, n=int(vals[r, f, b, flag])))


def literal(data, n, sums):
    """Assign every subpopulation a profile from the opposite region, then take means."""
    fold = t.assignment(data.levels)[0]
    test = direct.Direct(data)
    regions = []
    for i in [0, 1]:
        take = fold == i
        y = sums[take, 1, :, :, 1, 0]
        offset = data.sums[take, 1, -1, 1, 0] / data.n[take, 1, -1]
        count = n[take, 1]
        if (count.sum(axis=0) == 0.).any():
            raise ValueError('missing training category')
        regions.append((y - count * offset[:, None, None]).sum(axis=0) / count.sum(axis=0))
    pred = np.array(regions)[1 - fold, None]
    simple = test.train(np.ones(len(fold)))[0][1 - fold, None, :-1, -1]
    all_sites = np.sum(n * pred, axis=-1)
    full = np.concatenate([all_sites, np.zeros_like(data.n[:, :, -1:])], axis=2)
    tail = data.n.sum(axis=2)
    means = full.sum(axis=2) / tail
    valid = np.r_[data.edges, np.inf][None, None, :, None] > np.array([60., 126.])
    survive = (valid * data.n[..., None]).sum(axis=2)
    change = (valid * full[..., None]).sum(axis=2) / survive - means[..., None]
    val = np.average(change, weights=data.mass, axis=0)
    delta = all_sites - n.sum(axis=-1) * simple
    impact = (valid[:, :, :-1] / survive[:, :, None] - 1. / tail[..., None, None]) * delta[..., None]
    shift = np.average(impact, weights=data.mass, axis=0)
    return val, shift


def audit(data, items, rows):
    df = pd.read_csv(t.s.m.ROOT / 'results/radio_marks_main.csv')
    for label in ['joint', 'flux', 'multiple', 'bright']:
        base, n, sums = m.table(data, items, label)
        forecast, shift = literal(base, n, sums)
        forecast = np.concatenate([forecast, forecast[:1] - forecast[1:]])
        shift = np.concatenate([shift, shift[:1] - shift[1:]])
        for k, pop in enumerate(t.h.POP):
            for j, term in enumerate(['X60', 'X126']):
                pick = df[(df.model == label) & (df.term == term) & (df.layer == 'y4') &
                          (df.validation == 'joint') & (df['sample'] == pop)].iloc[0]
                pred_error = abs(forecast[k, j] - pick.predicted)
                delta_error = abs(shift[k, :, j].sum() - pick.change)
                if max(pred_error, delta_error) > 1.e-11:
                    raise ArithmeticError('explicit mean mismatch')
                rows['agreement'].append(dict(model=label, sample=pop, term=term,
                    forecast=forecast[k, j], pred_error=pred_error, change_error=delta_error))
                for i, edge in enumerate(t.BINS):
                    rows['contribution'].append(dict(model=label, sample=pop, term=term,
                         edge=edge, value=shift[k, i, j]))


def run():
    data, items = t.inputs(), a.combined()
    a.verify(data, items)
    rows = {k: [] for k in ['categories', 'agreement', 'contribution', 'projection', 'axes', 'checks']}
    audit(data, items, rows)
    base, whole, fields = m.table(data, items, 'shape')
    support(base, whole, rows)
    scale = (6, 0)
    old = m.one_fit(data, t.model(data), scale)
    joint = m.one_fit(data, m.model(*m.table(data, items, 'joint')), scale)
    for label in SHAPE:
        n, sums = narrow(whole, fields, label)
        cond, active = restrict(base, n, sums)
        fit = m.one_fit(base, cond, scale)
        for prev, baseline in [('distance', old), ('joint', joint)]:
            stats = dict(main=[], coverage=[], test=[])
            m.report(label, scale, fit, baseline, stats)
            rows['checks'].append(dict(baseline=prev, original=len(active), active=active.sum(),
                                       **stats['coverage'][0]))
            rows['projection'].extend([dict(reference=prev, **row) for row in stats['test']])
            if prev == 'distance':
                rows['axes'].extend(stats['main'])
    for k, series in rows.items():
        if series:
            col = 'shape_' + k
            a.write(col, series)
    print(pd.DataFrame(rows['checks']).to_string(index=False))


if __name__ == '__main__':
    run()
