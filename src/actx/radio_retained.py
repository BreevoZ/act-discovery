"""Z120. Account for finite retained groups under an explicit iid null."""
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from . import radio_scales as m

g, r, rs = m.g, m.r, m.rs
RADII = m.RADII
TERMS = ['galaxy', 'reference', 'raw', 'conditional', 'expected_raw', 'adjusted']
OPTIONS = ['common', 'separate', 'five', 'outside', 'prior_overlap', 'all', 'all_outside']


def factors(n, u, s):
    """Coefficient of the joint-survival population for the parent and kept mean."""
    n, u, s = np.broadcast_arrays(n, u, s)
    if not np.all((n >= 1) & (n == np.floor(n)) & (u > 0.) & (u <= s) & (s <= 1.)):
        raise ValueError('subset probability or arm size')
    q = 1. - u
    with np.errstate(divide='ignore'):
        denom = -np.expm1(n * np.log1p(-u))
        x = np.divide(s - u, q, out=np.zeros(q.shape), where=q > 0.)
        ratio = np.divide(-np.expm1(n * np.log1p(-x)), x,
                          out=n.astype(float), where=x > 0.)
    alpha = u * np.power(q, n - 1) / denom
    beta = alpha * ratio
    if not np.all((beta >= 0.) & (beta <= 1. + 1.e-12) & (alpha <= beta + 1.e-12)):
        raise ArithmeticError('weighted selection')
    return alpha, beta


def iid_delta(n, u, s, union, selected):
    a, b = factors(n, u, s)
    return (1. - b) * selected + (b - a) * union


def grouped_reference(random):
    code, data = random
    levels, tab = r.combine(code // 2, data[:, :, :, 0])
    count = tab[:, 0, :, :, 0]
    np.testing.assert_array_equal(tab[..., 0], np.broadcast_to(count[:, None], tab[..., 0].shape))
    # reference group, veto, cut, microwave radius
    field = (tab[..., 1] - tab[..., 2]).transpose(0, 2, 3, 1)
    return levels, count, field


def take(ref, levels, v, guard):
    code, num, field = ref
    k = np.searchsorted(code, levels)
    np.testing.assert_array_equal(code[k], levels)
    n = num[k, v, 0]
    joint = num[k, guard, 3]
    keep = num[k, v, 1]
    if np.any(joint <= 0.) or np.any(keep < joint):
        raise ArithmeticError('missing common support')
    avg = field[k, v, 0] / n[:, None]
    return joint / n, keep / n, field[k, guard, 3] / joint[:, None] - avg, (
        field[k, v, 1] / keep[:, None] - avg), n


def standard(sky, real, expected, conditional, mass, info):
    data = np.stack([real, expected, real - expected, conditional,
                     conditional - expected, real - conditional], axis=1)
    code, w = r.combine(sky // 2, mass)
    _, val = r.combine(sky // 2, data)
    return code, w, val, dict(info, groups=len(mass), cells=len(w), weight=w.sum())


def matched(v, label, h, support, flags, q, y, key, ref):
    guard = v if label == 'separate' else 2
    if label == 'five':
        keep = np.zeros(len(q), bool)
        keep[h.row] = (h.sizes[h.stratum].min(axis=1) >= 5)
        h = g.r.support(h, keep)[0]
    frame = g.r.support(h, support[guard])[0]
    levels, mass, gal, info = m.galaxy(q, frame, flags[v], y)
    aperture = gal[..., 0, 0] - gal[..., 0, 1]
    real = (aperture[:, :, 1] - aperture[:, :, 0]).mean(axis=1)
    u, s, union, selected, count = take(ref, levels, v, guard)
    # Each retained stratum has one sky/depth code and two nonempty, equal-mass arms.
    groups = frame.stratum
    base, i = np.unique(groups, return_index=True)
    cells = key[frame.row]
    np.testing.assert_equal(cells[i][np.searchsorted(base, groups)], cells)
    idx = np.repeat(np.searchsorted(levels, cells[i]), 2)
    n = frame.sizes[base].ravel()
    w = np.repeat(frame.overlap[base] * .5, 2)
    np.testing.assert_allclose(np.bincount(idx, w), mass, rtol=1.e-10)
    a, b = factors(n, u[idx], s[idx])
    c = np.bincount(idx, w * (b - a), minlength=len(mass))
    k = np.bincount(idx, w * (1. - b), minlength=len(mass))
    conditional = c[:, None] * union + k[:, None] * selected
    expected = mass[:, None] * selected
    extra = dict(strata=frame.strata, anchors=len(frame.row), disk=info['n_D'],
                 min_arm=int(n.min()), one_weight=w[n == 1].sum()/w.sum(),
                 alpha=(a @ w)/w.sum(), beta=(b @ w)/w.sum(),
                 dropped=0, refs=int(count.sum()))
    return standard(levels, real, expected, conditional, mass, extra)


def large(v, weight, y, key, flags, support, ref):
    """Redistribute only within large sky and depth groups after a radio cut."""
    active = np.flatnonzero(weight > 0.)
    levels, j = np.unique(key[active], return_inverse=True)
    allowed = support[-1][active]
    ok = (np.bincount(j) >= 20) & (np.bincount(j, allowed) > 0.)
    avail = np.isin(levels, ref[0][ref[1][:, 2, 3] > 0.])
    use = (ok & avail)[j]
    dropped = np.count_nonzero(~use)
    active = active[use]
    levels, j = np.unique(key[active], return_inverse=True)
    w = weight[active]
    mat = csr_matrix((w, (j, np.arange(len(j)))), shape=(len(levels), len(active)))
    mass = np.bincount(j, w)
    field = y[active, 0, :, 0] - y[active, 0, :, 1]
    kept = ~flags[v][0][active]
    den = mat @ kept.astype(float)
    if np.any(den <= 0.):
        raise ValueError('nonpositive denominator')
    real = (mat @ (field * kept[:, None])) * (mass / den)[:, None] - mat @ field
    _, _, _, selected, count = take(ref, levels, v, 2)
    expected = mass[:, None] * selected
    info = dict(strata=len(levels), anchors=len(active), disk=int(kept.sum()),
                min_arm=int(np.bincount(j).min()), one_weight=0., alpha='', beta='',
                dropped=dropped, refs=int(count.sum()))
    # No finite-group correction is assigned to these comparisons.
    return standard(levels, real, expected, expected.copy(), mass, info)


def summarize(label, grid, rows):
    fine = label in OPTIONS[:4]
    cells = np.unique(np.concatenate([x[0] for x in grid]))
    mass = np.zeros((len(cells), 3))
    data = np.zeros((len(cells), len(TERMS), 3, 3))
    for v, (block, w, value, info) in enumerate(grid):
        k = np.searchsorted(cells, block)
        mass[k, v] = w
        data[k, :, :, v] = value
        rows['support'].append(dict(case=label, veto=RADII[v], **info))
    if label != 'separate':
        np.testing.assert_allclose(mass, np.broadcast_to(mass[:, :1], mass.shape))
    mean = data.sum(axis=0) / mass.sum(axis=0)
    np.testing.assert_allclose(mean[2] - mean[4], mean[5], atol=1.e-12)
    for width, offset in m.GRIDS:
        group = g.r.region(cells, width, offset)
        _, w = r.combine(group, mass)
        _, values = r.combine(group, data)
        loo = (data.sum(axis=0) - values) / (mass.sum(axis=0) - w)[:, None, None]
        def se(x):
            return x.std(axis=0) * np.sqrt(len(w) - 1)
        contrast = m.contrast(mean)
        err, err_contrast = se(loo), se(m.contrast(loo))
        for j, term in enumerate(TERMS if fine else TERMS[:3]):
            meta = dict(case=label, sample=term, width=width, shift=offset, blocks=len(w))
            for i, tag in enumerate(m.TERMS):
                if i < 3 or width == 6:
                    rows['contrast'].append(dict(**meta, term=tag, value=contrast[j, i], se=err_contrast[j, i]))
            if width == 6:
                for a, v in np.ndindex(3, 3):
                    rows['main'].append(dict(case=label, sample=term, aperture=RADII[a], veto=RADII[v],
                                             value=mean[j, a, v], se=err[j, a, v]))
        if width == 6 and label in ['common', 'separate']:
            source = pd.read_csv(m.s.ROOT / 'results/radio_scales_main.csv')
            old = 'main' if label == 'common' else label
            check = source[(source['case'] == old) & (source['cut'] == 'D') & (source.field == 'ap') &
                           (source['sample'] == 'residual') & (source.layer == 'y4')].sort_values(['aperture', 'veto'])
            np.testing.assert_allclose(check.value, mean[2].ravel(), atol=2.e-12)
            np.testing.assert_allclose(check.se, err[2].ravel(), atol=2.e-12)
    print(label, 'raw at main, P', mean[2, 1, 1], contrast[2, 0],
          'adjusted', (mean[5, 1, 1], contrast[5, 0]) if fine else None, flush=True)


def run():
    q, env, y, hits = g.inputs()
    flags = [g.p.flags(hits, v) for v in range(3)]
    support = [~(d | a) for d, a in flags]
    key = 2 * rs.sky_blocks(q.ra.values, q.dec.values) + q.deep.values
    ref = grouped_reference(m.s.combined())
    outside = env['cluster_mas'] > 600000
    prior = g.m.design(q, env)
    weights = np.zeros(len(q))
    weights[prior.row] = .5 * prior.weight
    rows = {k: [] for k in ('main', 'support', 'contrast')}
    big = [weights, np.ones(len(q)), outside.astype(float)]
    for i, label in enumerate(OPTIONS):
        if i < 4:
            h = g.m.design(q, env, use=outside) if label == 'outside' else prior
            grid = [matched(v, label, h, support, flags, q, y, key, ref) for v in range(3)]
        else:
            grid = [large(v, big[i - 4], y, key, flags, support, ref) for v in range(3)]
        summarize(label, grid, rows)
    for k, entries in rows.items():
        m.s.write('retained_' + k, entries)


if __name__ == '__main__':
    run()
