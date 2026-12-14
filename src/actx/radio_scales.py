"""Z120. Vary angular aperture and radio exclusion on common matched strata."""
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from . import radio_scales_sums as s

g, r, rs = s.r.g, s.r, s.r.rs
RADII, LAYERS = s.d.RADII, s.d.MAPS
TERMS = ['aperture', 'veto', 'interaction', 'total', 'ap_small_veto', 'ap_large_veto',
         'veto_small_ap', 'veto_large_ap']
SAMPLES = ['galaxy', 'random', 'residual', 'near_residual', 'projected_residual', 'gap']
CUTS = ['D', 'A', 'joint', 'exchange']
GRIDS = [(6, 0), (12, 0), (12, 6), (18, 0), (18, 9), (24, 0), (24, 12)]


def contrast(x):
    """Last two axes are microwave and veto radius, respectively."""
    a, b = x[..., 0, 0], x[..., 0, -1]
    c, d = x[..., -1, 0], x[..., -1, -1]
    p, q = .5 * ((c - a) + (d - b)), .5 * ((b - a) + (d - c))
    interaction = (d - b) - (c - a)
    np.testing.assert_allclose(p + q, d - a, atol=1.e-10)
    return np.stack([p, q, interaction, d - a, c - a, d - b, b - a, d - c], axis=-1)


def galaxy(q, h, flags, field):
    """Sum both matched arms independently in each sky and tile-depth group."""
    code = 2 * rs.sky_blocks(q.ra.values, q.dec.values) + q.deep.values
    group = g.frames(h, *flags)
    base = group['all']
    levels = np.unique(code[base.row])
    result = np.empty((len(levels), 2, 4, 3, 4, 2))
    for j, key in enumerate(r.z.CUTS):
        m = group[key]
        i = np.searchsorted(levels, code[m.row])
        np.testing.assert_equal(levels[i], code[m.row])
        mat = csr_matrix((m.weight, (2 * i + m.arm, m.row)), shape=(2 * len(levels), len(q)))
        sums = np.asarray(mat.sum(axis=1)).reshape(-1, 2)
        if j == 0:
            mass = sums[:, 0]
        np.testing.assert_allclose(sums, np.broadcast_to(mass[:, None], sums.shape), rtol=1.e-10)
        raw = (mat @ field.reshape(len(q), -1)).reshape(-1, 2, 4, 3, 2)
        result[:, :, j] = raw.swapaxes(2, 3)
    sizes = dict(strata=base.strata, groups=len(levels), anchors=len(base.row),
                 **{'n_' + k: len(group[k].row) for k in CUTS[:3]})
    return levels, mass, result, sizes


def pair(real, random, v, weight=0, half=None):
    """Sum over depth only after applying group-specific normalization."""
    levels, mass, gal, sizes = real
    code, sums = random
    valid = np.ones(len(code), bool) if half is None else code % 2 == half
    key, ref = r.combine(code[valid] // 2, sums[valid, :, v, weight])
    idx = np.searchsorted(key, levels)
    np.testing.assert_equal(key[idx], levels)
    ref = ref[idx].swapaxes(1, 2)
    denominator = ref[..., 0]
    if np.any(denominator <= 0.) or np.any(denominator[:, 3] > denominator[:, 0] + 1.e-8):
        raise ArithmeticError('empty reference group')
    np.testing.assert_array_equal(denominator, np.broadcast_to(denominator[:, :, :1], denominator.shape))
    values = ref[..., 1:] / denominator[..., None]
    expected = mass[:, None, None, None, None] * values.reshape(len(levels), 4, 3, 4, 2)
    near, projected = gal[:, 0], gal[:, 1]
    observed = .5 * (near + projected)
    all_samples = np.stack([observed, expected, observed - expected, near - expected,
                            projected - expected, near - projected], axis=1)
    loc = levels // 2
    blocks, weights = r.combine(loc, mass)
    _, y = r.combine(loc, all_samples)
    details = dict(**sizes, weight=weights.sum(), blocks=len(weights),
                   ref_all=denominator[:, 0, 0].sum(), ref_joint=denominator[:, 3, 0].sum(),
                   min_joint=denominator[:, 3, 0].min())
    # block, sample, cut, microwave radius, product, aperture component
    return blocks, weights, np.concatenate([y[..., :1] - y[..., 1:], y], axis=-1), details


def changes(total):
    return np.concatenate([total[:, :, 1:] - total[:, :, :1],
                           total[:, :, 1:2] - total[:, :, 2:3]], axis=2)


def resample(blocks, mass, data, width, shift):
    cells = g.r.region(blocks, width, shift)
    keys, sums = r.combine(cells, np.column_stack([mass, data]))
    w, x = sums[:, 0], sums[:, 1:]
    value, se, loo = rs.summarize(w, x)
    draws = rs.bootstrap(w, x, n=g.m.REPS)
    lo, hi = np.percentile(draws, [2.5, 97.5], axis=0)
    norm = np.linalg.norm(x, axis=0)
    if not np.all(norm > 0.):
        raise ArithmeticError('empty contrast')
    p = rs.sign(x / norm, n=g.m.SIGNS)
    holm = rs.holm(p)
    return [dict(term=k, width=width, shift=shift, cells=len(keys), max_weight=w.max()/w.sum(),
                 value=value[i], se=se[i], lo=lo[i], hi=hi[i], p=p[i], holm=holm[i],
                 delete_min=loo[:, i].min(), delete_max=loo[:, i].max())
            for i, k in enumerate(TERMS[:3])]


def check_original(total, mass, v, original):
    """Recover all means and paired deletion errors for the Z61 diagonal."""
    level = np.concatenate([total, changes(total)], axis=2)
    avg, se, _ = rs.summarize(mass, level[:, :3, :, v])
    entries = [original.loc[(RADII[v], who, stage, layer, what), ['value', 'se']].values
               for who in r.SKY for stage in r.OPERATIONS for layer in LAYERS for what in g.FIELDS]
    got = np.stack([avg, se], axis=-1).reshape(-1, 2)
    np.testing.assert_allclose(got, entries, rtol=2.e-10, atol=5.e-11)
    return np.max(abs(got - entries))


def summarize(label, grid, rows):
    """Use the full v-specific mass for the separate-support sensitivity diagnostic."""
    blocks = np.unique(np.concatenate([q[0] for q in grid]))
    mass = np.zeros((len(blocks), 3))
    by = np.zeros((len(blocks), 6, 4, 3, 3, 4, 3))
    for v, (cells, w, total, info) in enumerate(grid):
        idx = np.searchsorted(blocks, cells)
        mass[idx, v] = w
        by[idx, :, :, :, v] = changes(total)
        rows['support'].append(dict(case=label, veto=RADII[v], **info))
    # Axes after swap are sample, cut, layer, component, microwave radius, veto radius.
    by = np.moveaxis(by, (3, 4), (-2, -1))
    fixed = label != 'separate'
    if fixed:
        np.testing.assert_allclose(mass, np.broadcast_to(mass[:, -1:], mass.shape), rtol=1.e-10)
        for _, _, total, _ in grid:
            np.testing.assert_allclose(total[:, :, 0], grid[0][2][:, :, 0], atol=1.e-9)
    w = mass.sum(axis=0)
    total = by.sum(axis=0)
    mean = total / w
    deleted = (total - by) / (w - mass)[:, None, None, None, None, None]
    def spatial(x):
        return x.std(axis=0) * np.sqrt(len(blocks) - 1.)
    err = spatial(deleted)
    est, sem = contrast(mean), spatial(contrast(deleted))
    if label == 'main':
        signal = by[:, 2, 0, 0, 0]
        score = contrast(signal)[:, :3]
        for width, offset in GRIDS:
            rows['test'].extend(resample(blocks, mass[:, 0], score, width, offset))
        for i, c in enumerate(blocks):
            for j, k in enumerate(SAMPLES[:3]):
                rows['blocks'].append(dict(cell=c, weight=mass[i, 0], sample=k,
                    **{f'a{a}_v{v}': by[i, j, 0, 0, 0, a, v] for a in range(3) for v in range(3)}))
    for idx in np.ndindex(mean.shape[:4]):
        u, cut, m, f = idx
        if label != 'main' and (u != 2 or cut != 0 or m != 0 or f != 0):
            continue
        if f and (m or u > 2 or cut != 0):
            continue
        base = dict(case=label, sample=SAMPLES[u], cut=CUTS[cut], layer=LAYERS[m], field=g.FIELDS[f])
        for a, v in np.ndindex(3, 3):
            rows['main'].append(dict(**base, aperture=RADII[a], veto=RADII[v],
                                     value=mean[idx][a, v], se=err[idx][a, v]))
        for j, name in enumerate(TERMS):
            rows['contrast'].append(dict(**base, term=name, value=est[idx][j], se=sem[idx][j]))
    if label == 'main':
        print(label, mean[2, 0, 0, 0], err[2, 0, 0, 0], rows['test'][:3], flush=True)


def run():
    original = pd.read_csv(s.ROOT / 'results/radio_random_profile.csv')
    original = original[original.test == 'main'].set_index(['radius', 'sample', 'stage', 'map', 'field'])
    random = s.combined()
    q, env, field, hits = g.inputs()
    flags = [g.p.flags(hits, v) for v in range(3)]
    rows = {key: [] for key in ('support', 'main', 'contrast', 'test', 'blocks')}
    for label, args in [('main', {}), ('no_clusters', dict(use=env['cluster_mas'] > 600000)),
                        ('clusters', dict(use=env['cluster_mas'] <= 600000)), ('survey', dict(survey=True)),
                        ('fine_z', dict(dz=50))]:
        h = g.m.design(q, env, **args)
        fixed = g.r.support(h, ~(flags[2][0] | flags[2][1]))[0]
        real = [galaxy(q, fixed, f, field) for f in flags]
        if label == 'main':
            separate = []
            for v, f in enumerate(flags):
                data = pair(galaxy(q, h, f, field), random, v)
                _, w, val, info = data
                info['max_diagonal_error'] = check_original(val, w, v, original)
                print('original', v, info['max_diagonal_error'], flush=True)
                separate.append(data)
            summarize('separate', separate, rows)
            for case, opts in [('half0', dict(half=0)), ('half1', dict(half=1)),
                               ('weight', dict(weight=1))]:
                summarize(case, [pair(t, random, v, **opts) for v, t in enumerate(real)], rows)
        ref = int(label == 'survey')
        summarize(label, [pair(t, random, v, weight=ref) for v, t in enumerate(real)], rows)
        print('completed', label, flush=True)
    for key, data in rows.items():
        if key == 'support':
            for row in data:
                row.setdefault('max_diagonal_error', '')
        s.write(key, data)


if __name__ == '__main__':
    run()
