"""Z126. Separate the first ten arcseconds of the paired disk-selection effect."""
import numpy as np
import pandas as pd

from . import radio_central_sums as a, radio_symmetric as h

s, rs, g, m = a.s, h.rs, h.g, h.m
RADII = list(a.EDGES) + [126, 144, 'reciprocal']
OBS = ['small', 'center', 'large', 'aperture']
COMP = ['C', 'H', 'D', 'total', 'mutual', 'after_mutual']


def align(design, levels, data):
    code, by = h.split(data, *design[1:])
    _, i, j = np.intersect1d(levels, code, return_indices=True)
    out = np.zeros((len(levels),) + by.shape[2:])
    out[i] = by[j, 0]
    return out


def hits(region, design, gal, rnd, linked):
    """Cumulative hit sums. The final check changes only the galaxy criterion."""
    raw = region.table[:, :, 0]
    full = raw[:, :, :1, 0]
    stored = full - raw[..., 1, :]
    fine = np.stack([align(design, region.level, x) for x in (gal, rnd)], axis=1).cumsum(axis=2)
    np.testing.assert_array_equal(fine[:, :, -1, 0], stored[:, :, 0, 0])
    np.testing.assert_allclose(fine[:, :, -1], stored[:, :, 0], atol=1.e-7, rtol=1.e-10)
    core = fine[:, :, a.CENTRAL:a.CENTRAL+1].copy()
    core[:, 0, 0] = align(design, region.level, linked).sum(axis=1)
    if np.any(core[:, 0, 0, 0] > fine[:, 0, a.CENTRAL, 0]):
        raise ArithmeticError('reciprocal support')
    x = np.concatenate([fine[:, :, :-1], stored, core], axis=2)
    if np.any(np.diff(x[:, :, :-1, 0], axis=2) < 0.):
        raise ValueError('non-nested radio selection')
    return full, x


def profile(x):
    y = x[..., 1:].reshape(x.shape[:-1] + (3, 4))
    return np.concatenate([y, y[..., 2:3, :] - y[..., :1, :]], axis=-2)


def step(full, hit):
    """Minus the incidence times the contrast between hit sites and survivors."""
    n, k = full[..., 0], hit[..., 0]
    if np.any(k < 0.) or np.any(k >= n):
        raise ValueError('invalid group size')
    keep = full - hit
    p = k / n
    stay = profile(keep) / keep[..., 0, None, None]
    removed = profile(hit)
    contrast = np.divide(removed, k[..., None, None], out=np.zeros_like(removed),
                         where=k[..., None, None] > 0.) - stay
    delta = stay - profile(full) / n[..., None, None]
    np.testing.assert_allclose(delta, -p[..., None, None] * contrast, atol=1.e-10)
    return p, delta


def components(delta):
    """Hold the central cut fixed and rebase the two larger vetoes on its survivors."""
    small, middle, large = delta[..., -4, :, :], delta[..., -3, :, :], delta[..., -2, :, :]

    def choose(x):
        return np.stack((x[..., 1, :], x[..., 3, :]), axis=-2)

    center, linked = choose(delta[..., a.CENTRAL, :, :]), choose(delta[..., -1, :, :])
    total = np.stack([middle[..., 1, :], .5 * (small[..., 3, :] + large[..., 3, :])], axis=-2)
    rest = total - center
    return np.stack([center, rest, center - rest, total, linked, total - linked], axis=-3)


def paired(x):
    return np.concatenate([x, x[:, :1] - x[:, 1:2]], axis=1)


def analyze(design, region, gal, rnd, linked, rows):
    full, hit = hits(region, design, gal, rnd, linked)
    p, delta = step(full, hit)
    mass = region.table[:, 0, :, 0, 0, 0].sum(axis=1)
    cells, weights, rates = h.reduced(region, mass, p)
    rate, e_rate, _ = rs.summarize(weights, rates)
    _, _, stats = h.reduced(region, mass, paired(delta))
    avg, error, _ = rs.summarize(weights, stats)
    for j, pop in enumerate(h.POP):
        for i, radius in enumerate(RADII):
            tag = dict(area=region.name, sample=pop, radius=radius)
            if j < 2:
                n = hit[:, j, i, 0]
                rows['support'].append(dict(**tag, total=int(full[:, j, 0, 0].sum()), hits=int(n.sum()),
                    groups=len(n), empty=(n == 0.).sum(), rate=rate[j, i], se=e_rate[j, i]))
            for u, target in enumerate(OBS):
                for l, layer in enumerate(m.LAYERS):
                    val = avg[j, i, u, l]
                    row = dict(**tag, obs=target, layer=layer, value=val, se=error[j, i, u, l])
                    if j < 2:
                        # Average over the hit mass, without dropping groups in the step.
                        w = rates[:, j, i]
                        if w.sum() <= w.max():
                            raise ArithmeticError('concentrated support')
                        diff = -stats[:, j, i, u, l]
                        loo = (diff.sum() - diff) / (w.sum() - w)
                        row.update(conditional=diff.sum() / w.sum(),
                                   cond_se=np.sqrt((len(w) - 1.) * np.var(loo)))
                        np.testing.assert_allclose(row['conditional'] * rate[j, i], -val, atol=1.e-12)
                    rows['trace'].append(row)
    part = components(delta)
    # Direct rebasing of survivor sums with the same uncut group masses.
    first = hit[:, :, a.CENTRAL:a.CENTRAL+1]
    _, rebased = step(full - first, hit[:, :, -4:-1] - first)
    np.testing.assert_allclose(part[:, :, 1, 0], rebased[:, :, 1, 1], atol=1.e-10)
    np.testing.assert_allclose(part[:, :, 1, 1], rebased[:, :, ::2, 3].mean(axis=2), atol=1.e-10)
    _, _, values = h.reduced(region, mass, paired(part))
    y, se, _ = rs.summarize(weights, values)
    for j, pop in enumerate(h.POP):
        for k, label in enumerate(COMP):
            for u, target in enumerate(['center', 'aperture']):
                for l, layer in enumerate(m.LAYERS):
                    rows['parts'].append(dict(area=region.name, sample=pop, term=target,
                        component=label, layer=layer, value=y[j, k, u, l], se=se[j, k, u, l]))
    old = pd.read_csv(s.m.ROOT / 'results/radio_symmetric_blocks.csv')
    for u, target in enumerate(['center', 'aperture']):
        before = old[(old.area == region.name) & (old.term == target)]
        val = values[:, 2, :, u, 0]
        np.testing.assert_array_equal(before.cell, cells)
        np.testing.assert_array_equal(before.mass, weights)
        np.testing.assert_allclose(before.symmetric, val[:, 3], atol=1.e-8, rtol=1.e-10)
        for i, cell in enumerate(cells):
            rows['blocks'].append(dict(area=region.name, cell=cell, term=target, mass=weights[i],
                                       **dict(zip(COMP, val[i], strict=True))))
    return cells, weights, values[:, 2, :3, 1, 0]


def tests(panels, scale, reps=g.m.REPS, signs=g.m.SIGNS):
    """Common sign and bootstrap draws with separate regional denominators."""
    blocks = [g.r.region(k, *scale) for name, labels, k, w, y in panels]
    cells = np.unique(np.concatenate(blocks))
    fields = [(name, key) for name, labels, *_ in panels for key in labels]
    wt = np.zeros((len(cells), len(fields)))
    data = np.zeros_like(wt)
    start = 0
    for key, (name, labels, k, w, y) in zip(blocks, panels, strict=True):
        if y.shape != (len(w), len(labels)) or np.any(w <= 0.):
            raise ValueError('blocks')
        idx = np.searchsorted(cells, key)
        group = slice(start, start + len(labels))
        np.add.at(wt[:, group], idx, w[:, None])
        np.add.at(data[:, group], idx, y)
        start += len(labels)
    draws, skipped = h.joint(wt, data, reps)
    lo, hi = np.percentile(draws, [2.5, 97.5], axis=0)
    norm = np.linalg.norm(data, axis=0)
    if np.any(norm == 0.) or not np.isfinite(norm).all():
        raise ValueError('degenerate contrast')
    p = rs.sign(data / norm, n=signs)
    adjusted = rs.holm(p)
    out = []
    for i, (area, label) in enumerate(fields):
        mask = wt[:, i] > 0.
        value, err, loo = rs.summarize(wt[mask, i], data[mask, i])
        out.append(dict(area=area, term=label, width=scale[0], offset=scale[1],
                        blocks=mask.sum(), union=len(cells), missing=skipped,
                        value=value, se=err, lo=lo[i], hi=hi[i], minimum=loo.min(),
                        maximum=loo.max(), p=p[i], holm=adjusted[i]))
    return out


def run():
    gal, fine, linked, error = a.galaxies()
    print('all galaxy sums at 72 arcsec', error, flush=True)
    rnd, near = s.combined(), a.combined()
    rows = {k: [] for k in ['support', 'trace', 'parts', 'blocks', 'test']}
    panels = []
    for design in h.SCENARIOS:
        region = h.intersect(gal, rnd, design)
        data = analyze(design, region, fine, near, linked, rows)
        panels.append((region.name, COMP[:3], *data))
    for scale in m.GRIDS:
        rows['test'].extend(tests(panels[:2], scale))
    for key, data in rows.items():
        a.write(key, data)
    print(pd.DataFrame(rows['test'][:6]).to_string(index=False))


if __name__ == '__main__':
    run()
