"""Z131b. DESI stack levels, within-class responses and independent profile audit."""
import numpy as np
import pandas as pd

from . import radio_completeness as j

z, t, c, p = j.z, j.t, j.c, j.p
METRICS = ['initial', 'weighted', 'change', 'clean_unit', 'clean_weighted', 'clean_change',
           'initial_veto', 'weighted_veto', 'veto_change', 'composition', 'within_hit',
           'within_clear', 'veto_within']
MODES = ['comp', 'catalogue', 'clip', 'local', 'other']
KEYS = ['before', 'after', 'veto']
ANGULAR = np.r_[np.repeat(t.BINS, 8), np.inf]


def avg(total, count):
    return np.divide(total, count, out=np.zeros_like(total, float), where=count > 0.)


def split(table, idx, radius, field=5):
    """Symmetric mixture identity including groups with zero hits."""
    hit = ANGULAR <= radius
    x = table[:, :, [0, idx]]
    h, r = x[..., hit, :].sum(axis=-2), x[..., ~hit, :].sum(axis=-2)
    count = h[..., 0] + r[..., 0]
    if not np.all((h[:, :, 0, 0] > 0.) == (h[:, :, 1, 0] > 0.)):
        raise ValueError('changed support')
    rate = avg(h[..., 0], count)
    f = avg(h[..., field] + r[..., field], count)
    close = avg(h[..., field], h[..., 0])
    clean = avg(r[..., field], r[..., 0])

    def delta(a):
        return a[..., 1] - a[..., 0]
    prop = rate.mean(axis=-1)
    comp = delta(rate) * (close - clean).mean(axis=-1)
    within_hit = prop * delta(close)
    within_clear = (1. - prop) * delta(clean)
    veto_within = prop * (delta(clean) - delta(close))
    veto = clean - f
    np.testing.assert_allclose(comp + within_hit + within_clear, delta(f), atol=1.e-11)
    np.testing.assert_allclose(veto_within - comp, delta(veto), atol=1.e-11)
    return np.stack([f[..., 0], f[..., 1], delta(f), clean[..., 0], clean[..., 1], delta(clean),
                     veto[..., 0], veto[..., 1], delta(veto), comp, within_hit, within_clear,
                     veto_within], axis=-1)


def model(data, table):
    """Assign the fitted y value explicitly to both populations and every class."""
    base, n, y = p.m.table(data, p.a.combined(), 'joint')
    folds = t.assignment(data.levels)[0]
    intercept = base.sums[:, 1, -1, 1, 0] / base.n[:, 1, -1]
    fitted = np.zeros((len(n), 81))
    for k in range(2):
        train = folds != k
        for r in range(10):
            for mark in range(8):
                w = n[train, 1, r, mark]
                val = y[train, 1, r, mark, 1, 0]
                fitted[folds == k, 8 * r + mark] = (val - w * intercept[train]).sum() / w.sum()
    out = table[..., :1].copy()
    return np.concatenate([out, out * fitted[:, None, None, :, None]], axis=-1)


def audit(data, mass, table):
    old = pd.read_csv(z.ROOT / 'results' / 'radio_completeness_field.csv')
    cols = ['area', 'contrast', 'weights', 'step']
    old = old.query("depth == 'all' and field == 'F21' and layer == 'y4'").set_index(cols)
    prev = pd.read_csv(z.ROOT / 'results' / 'radio_populations_main.csv')
    prev = prev.query("layer == 'y4' and term == 'X126'").set_index(['validation', 'label'])
    forecast = model(data, table)
    fold = t.assignment(data.levels)[0]
    errors = []
    for k, label in enumerate(c.MODES[1:], start=1):
        for kind, x in [('measured', split(table, k, 126)), ('predicted', split(forecast, k, 126, 1))]:
            by = np.einsum('ij,nja->nia', z.ROLE, x)
            for i, area in enumerate(t.FOLDS):
                out = np.average(by, axis=0, weights=mass * ((fold == i) | (i == 2)))
                new_errors, unit = [], []
                for u, tracer in enumerate(z.LABELS):
                    for step, metric in zip(KEYS, ['change', 'clean_change', 'veto_change'], strict=True):
                        stored = old.loc[(area, tracer, label, step), kind]
                        new_errors.append(abs(out[u, METRICS.index(metric)] - stored))
                    if u >= 3:
                        tag = 'paired_' + (tracer[0] if u != 5 else 'A-E')
                        name = 'observed' if kind == 'measured' else 'predicted'
                        unit.append(abs(out[u, METRICS.index('initial_veto')] - prev.loc[(area, tag), name]))
                if max(unit + new_errors) > 1.e-11:
                    raise ArithmeticError('independent level check')
                errors.append(dict(weights=label, kind=kind, area=area, terms=len(new_errors),
                                 previous=max(unit), change=max(new_errors)))
    return errors


def fieller(x, y, cov, critical=1.959963984540054):
    """Invert the pointwise normal test of y-r*x. Report disconnected sets explicitly."""
    a = x*x - critical**2 * cov[0, 0]
    b = -2. * (x*y - critical**2 * cov[0, 1])
    c0 = y*y - critical**2 * cov[1, 1]
    det = b*b - 4.*a*c0
    if a == 0.:
        if b == 0.:
            return ('all' if c0 <= 0. else 'empty'), np.nan, np.nan
        return ('left' if b > 0. else 'right'), -c0/b, np.nan
    if det < 0. or (det == 0. and a < 0.):
        return ('all' if a < 0. else 'empty'), np.nan, np.nan
    r = np.sort((-b + np.array([-1., 1.]) * np.sqrt(det)) / (2.*a))
    return ('bounded' if a > 0. else 'outside'), *r

def statistics(levels, mass, effects, want_ratio):
    vectors = np.einsum('ij,nja->nia', z.ROLE, effects)
    scores = np.column_stack([mass, (mass[:, None, None] * vectors).reshape(len(mass), -1)])
    blocks = z.collapse(levels, (6, 0), scores)
    def convert(sums):
        return (sums[:, 1:] / sums[:, :1]).reshape(len(sums), len(z.LABELS), -1)
    y, se, loo = z.leave(blocks, convert)
    ratios = []
    if want_ratio:
        draws = convert(z.boot(blocks, seed=511762))
        for i in (3, 4):
            for label, cols in [('initial', [0, 2]), ('clean', [3, 5])]:
                x, delta = y[i, cols]
                parts = np.split(loo[:, i][:, cols], [len(blocks[0])])
                cov = sum((len(u) - 1.) * np.cov(u.T, ddof=0) for u in parts)
                np.testing.assert_allclose(cov.diagonal(), se[i, cols]**2, atol=1.e-14)
                kind, lo, hi = fieller(x, delta, cov)
                dist = draws[:, i][:, cols]
                if kind == 'bounded' and np.all(dist[:, 0] != 0.):
                    low, high = np.quantile(dist[:, 1] / dist[:, 0], [.025, .975])
                else:
                    low, high = np.nan, np.nan
                ratios.append(dict(contrast=z.LABELS[i], step=label, base=x, change=delta,
                      kind=kind, estimate=delta/x if kind == 'bounded' else np.nan, lo=lo, hi=hi,
                      boot_lo=low, boot_hi=high, opposite=np.count_nonzero(x * dist[:, 0] <= 0.)))
    return y, se, ratios


def run():
    data = t.inputs()
    table = c.arrays(data)[0]
    mass = z.prepare(data, 'paired', 'A', False, False).mass
    agree = audit(data, mass, table)
    rows, ratios = [], []
    fold = t.assignment(data.levels)[0]
    for mode in MODES:
        for radius in [126, 144]:
            effects = split(table, c.MODES.index(mode), radius)
            for k, area in enumerate(t.FOLDS):
                w = mass * ((fold == k) | (k == 2))
                y, se, extra = statistics(data.levels, w, effects, k == 2 and mode in ['comp', 'catalogue'])
                for entry in extra:
                    ratios.append(dict(weights=mode, radius=radius, **entry))
                for u, label in enumerate(z.LABELS):
                    for m, metric in enumerate(METRICS):
                        rows.append(dict(weights=mode, area=area, radius=radius, contrast=label,
                                         metric=metric, value=y[u, m], se=se[u, m]))
    c.write('levels', rows)
    c.write('ratios', ratios)
    c.write('agreement', agree)
    print(pd.DataFrame(ratios[:4]).to_string(index=False))


if __name__ == '__main__':
    run()
