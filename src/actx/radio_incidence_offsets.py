"""Z130b. Local incidence contrasts with paired endpoint selection."""
import numpy as np
import pandas as pd

from . import radio_incidence_offsets_sums as m

z, t, p = m.z, m.t, m.p
METHODS = ['on', 'off', 'difference']
PRIMARY = ['E', 'E-R']


def endpoint(values, mass):
    """Compare the two endpoints using identical initial weights at every radius."""
    count = values.sum(axis=-1)
    np.testing.assert_allclose(count[:, :, 0], count[:, :, 1], rtol=1.e-12, atol=1.e-8)
    good = (count > 0.).all(axis=(1, 2)) & (mass > 0.)
    x = np.zeros_like(values[..., :-1], dtype=float)
    x[good] = values[good, ..., :-1].cumsum(axis=-1) / count[good, ..., None]
    d = x[:, :, :1] - x[:, :, 1:]
    by = np.einsum('kp,npjf->nkjf', z.ROLE, np.concatenate([x, d], axis=2))
    return good, by


def totals(mass, good, outcomes):
    if not np.isfinite(outcomes[good]).all() or not np.any(mass[good] > 0.):
        raise ValueError('no usable pairs')
    w = mass * good
    return np.column_stack([w, outcomes.reshape(len(w), -1) * w[:, None]])


def ratio(x):
    if (x[:, 0] <= 0.).any():
        raise ArithmeticError('empty region')
    return x[:, 1:] / x[:, :1]


def test(levels, mass, good, effects, labels, edges):
    rows = []
    compact = totals(mass, good, effects)
    value = ratio(compact.sum(axis=0, keepdims=True))[0]
    for scale in t.m.GRIDS:
        blocks = z.collapse(levels, scale, compact)
        draw = ratio(z.boot(blocks, seed=432669))
        err, critical, lo, hi = t.simultaneous(value, draw)
        for j, (name, r) in enumerate((tag, d) for tag in labels for d in edges):
            rows.append(dict(width=scale[0], offset=scale[1], contrast=name, radius=r,
                 draws=len(draw), critical=critical, regions=sum(map(len, blocks)),
                 value=value[j], se=err[j], lo=lo[j], hi=hi[j]))
    return rows


def estimate(levels, mass, good, effects):
    groups = z.collapse(levels, (6, 0), totals(mass, good, effects))
    y, se, loo = z.leave(groups, ratio)
    return [v.reshape(effects.shape[1:]) for v in (y, se, loo.min(axis=0), loo.max(axis=0))]

def run():
    data = t.inputs()
    design = z.prepare(data, 'paired', 'A', False, False)
    levels, mass = data.levels, design.mass
    fold = t.assignment(levels)[0]
    table = m.arrays(data)
    mask, ref = endpoint(table[m.CASES.index('pair')], mass)
    indices = [z.LABELS.index(k) for k in PRIMARY]
    radii = np.searchsorted(m.EDGES, z.PRIMARY)
    effects = ref[:, indices, 2][:, :, radii]
    tests = test(levels, mass, mask, effects, PRIMARY, z.PRIMARY)
    rows, supp, comparison = [], [], []
    for tag, v in zip(m.CASES, table, strict=True):
        good, by = endpoint(v, mass)
        if tag == 'center':
            np.testing.assert_equal(good, mass > 0.)
            np.testing.assert_allclose(by[good, :3, 0, :len(t.BINS)] * mass[good, None, None],
                                       design.band[good].cumsum(axis=-1), atol=1.e-10)
        for j, label in enumerate(z.LABELS[:3]):
            n = v[:, j, 0].sum(axis=-1)
            supp.append(dict(control=tag, sample=label, groups=good.sum(),
                 lost_groups=((mass > 0.) & ~good).sum(), cells=len(np.unique(levels[good] // 2)),
                 mass=mass[good].sum(), fraction=mass[good].sum() / mass.sum(),
                 total=n[good].sum(), minimum=n[good].min()))
        for area, take in [('all', fold >= 0), ('middle', fold == 0), ('outer', fold == 1),
                           ('shallow', levels % 2 == 0), ('deep', levels % 2 == 1)]:
            if area != 'all' and tag not in ['pair', 'isotropic', 'weighted']:
                continue
            value, se, lo, hi = estimate(levels, mass, good & take, by)
            for i, name in enumerate(z.LABELS):
                for ir, r in enumerate(m.EDGES):
                    rows.append(dict(control=tag, area=area, contrast=name, radius=r,
                        on=value[i, 0, ir], off=value[i, 1, ir], value=value[i, 2, ir],
                        se=se[i, 2, ir], minimum=lo[i, 2, ir], maximum=hi[i, 2, ir]))
        if tag != 'pair':
            delta = by[:, :, 2] - ref[:, :, 2]
            value, se, lo, hi = estimate(levels, mass, mask & good, delta)
            for i, name in enumerate(z.LABELS):
                for ir, r in enumerate(m.EDGES):
                    comparison.append(dict(control=tag, contrast=name, radius=r,
                         change=value[i, ir], se=se[i, ir], minimum=lo[i, ir], maximum=hi[i, ir]))
    for key, dest in [('support', supp), ('profile', rows), ('test', tests), ('change', comparison)]:
        z.write('offsets_' + key, dest)
    print(pd.DataFrame(tests[:6]).to_string(index=False))


if __name__ == '__main__':
    run()
