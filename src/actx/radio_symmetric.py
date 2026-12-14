"""Z121. Paired cluster exclusions and the composition of a radio-induced change."""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import radio_symmetric_sums as s, radio_scales as m

rs, r, g = s.rs, s.r, s.g
SCENARIOS = [
    ('act', 'whole', 10., False), ('west_both', 'west', 10., True),
    ('west_act', 'west', 10., False), ('west_x', 'west', 0., True),
    ('east_act', 'east', 10., False),
    *[('act_' + str(int(rad * 10)), 'whole', rad, False) for rad in [2.1, 5., 15., 20.]]]
TERMS = ['full', 'outside', 'within', 'composition', 'removed']
POP = ['galaxy', 'random', 'residual']
CASES = ['symmetric', 'original', 'galaxy_only', 'reference_only', 'within', 'composition', 'removed']


@dataclass
class Region:
    name: str
    level: np.ndarray
    table: np.ndarray
    all_n: int
    discarded: int


def split(data, side, radius, use_x):
    """Split each geographic and depth group without changing the weighting."""
    keys, table = data
    levels, west, band, xray = s.unpack(keys)
    keep = {'west': west, 'east': ~west, 'whole': np.ones(len(levels), bool)}[side]
    inside = (band < np.searchsorted(s.BANDS, radius, side='right')) | (xray & use_x)
    code, v = np.unique(levels[keep], return_inverse=True)
    result = np.zeros((len(code), 2) + table.shape[1:])
    np.add.at(result, (v, inside[keep].astype(int)), table[keep])
    np.testing.assert_allclose(result.sum(axis=1), r.combine(levels[keep], table[keep])[1], atol=1.e-8)
    return code, result


def intersect(gal, rnd, design):
    name, *args = design
    a, x = split(gal, *args)
    b, y = split(rnd, *args)
    levels, i, j = np.intersect1d(a, b, return_indices=True)
    full = np.stack([x[i], y[j]], axis=1)
    counts = full[..., 0]
    good = ((counts[:, 0, 0, 0, 0] >= 20) & (counts[:, :, 0, 2, 3] > 0).all(axis=1))
    n = int(x[:, :, 0, 0, 0].sum())
    table = full[good]
    used = int(table[:, 0, :, 0, 0, 0].sum())
    return Region(name, levels[good], table, n, n - used)


def means(table):
    """Input shape (group, population, zone, veto radius, cut, count plus values)."""
    n = table[..., 0, None, None]
    z = table[..., 1:].reshape(table.shape[:-1] + (3, 4))
    if np.any(n[:, :, 0] <= 0.) or np.any(n < 0.):
        raise ValueError('empty outside population')
    total = n.sum(axis=2)
    out = z[:, :, 0] / n[:, :, 0]
    all_mean = z.sum(axis=2) / total
    pct = n[:, :, 1] / total
    inside = np.divide(z[:, :, 1], n[:, :, 1], out=np.zeros_like(out), where=n[:, :, 1] > 0.)
    diff = inside - out
    # Each difference uses the no-cut denominator for the same veto scale.
    def delta(a):
        return a[:, :, :, 1:] - a[:, :, :, :1]
    within = pct[:, :, :, 1:] * delta(diff)
    composition = delta(pct) * diff[:, :, :, :1]
    removed = delta(all_mean) - delta(out)
    np.testing.assert_allclose(removed, within + composition, atol=1.e-10)
    # group, population, term, geometry, map, aperture radius, veto radius
    data = np.stack([delta(all_mean), delta(out), within, composition, removed], axis=2)
    return data.transpose(0, 1, 2, 4, 6, 5, 3), pct[..., 0, 0]


def reduced(region, weights, x):
    c, w = r.combine(region.level // 2, weights)
    _, val = r.combine(region.level // 2, x * weights.reshape((-1,) + (1,) * (x.ndim - 1)))
    return c, w, val


def measure(region, rows):
    data, pct = means(region.table)
    counts = region.table[..., 0]
    full = counts[:, 0, :, 0, 0].sum(axis=1)
    outside = counts[:, 0, 0, 0, 0]
    # Selection effects at the original 2.1 arcmin. Veto radius index 1.
    step = data[..., 1, 1]
    # The decomposition also applies to paired contrasts of radii.
    P = m.contrast(data)[..., 0]
    ops = np.stack([step, P], axis=-1)
    both = np.concatenate([ops, ops[:, 0:1] - ops[:, 1:2]], axis=1)
    cells, weights, by = reduced(region, full, both)
    y, se, _ = rs.summarize(weights, by)
    for j, pop in enumerate(POP):
        for k, name in enumerate(TERMS):
            for i, cut in enumerate(m.CUTS[:3]):
                for l, layer in enumerate(m.LAYERS):
                    for v, term in enumerate(['center', 'aperture']):
                        idx = j, k, i, l, v
                        rows['parts'].append(dict(area=region.name, sample=pop, cut=cut, layer=layer,
                                                  term=term, component=name, value=y[idx], se=se[idx]))
    a, b = ops[:, 0], ops[:, 1]
    estimates = np.stack([a[:, 1] - b[:, 1], a[:, 0] - b[:, 0], a[:, 1] - b[:, 0],
                          a[:, 0] - b[:, 1], *[a[:, j] - b[:, j] for j in (2, 3, 4)]], axis=1)
    np.testing.assert_allclose(estimates[:, 1] - estimates[:, 0], estimates[:, 4] + estimates[:, 5],
                               atol=1.e-9)
    _, _, contrast = reduced(region, full, estimates)
    _, adjusted, alt = reduced(region, outside, estimates)
    for label, mass, vals in [('full', weights, contrast), ('outside', adjusted, alt)]:
        value, err, _ = rs.summarize(mass, vals)
        for j, op in enumerate(CASES):
            for k, tag in enumerate(['center', 'aperture']):
                rows['main'].append(dict(area=region.name, weight=label, case=op, term=tag,
                    value=value[j, 0, 0, k], se=err[j, 0, 0, k]))
        if label == 'outside' and region.name == 'act':
            check = pd.read_csv(s.m.ROOT / 'results/radio_scales_retained_main.csv')
            old = check[(check['case'] == 'all_outside') & (check['sample'] == 'raw') &
                        (check.aperture == 2.1) & (check.veto == 2.1)].iloc[0]
            np.testing.assert_allclose([value[2, 0, 0, 0], err[2, 0, 0, 0]], [old.value, old.se],
                                       atol=1.e-10, rtol=1.e-9)
    for j, name in enumerate(POP[:2]):
        n = counts[:, j]
        rows['support'].append(dict(area=region.name, sample=name, groups=len(full), blocks=len(cells),
            original_galaxies=region.all_n, dropped_galaxies=region.discarded,
            total=int(n[:, :, 1, 0].sum()), outside=int(n[:, 0, 1, 0].sum()),
            disk_outside=int(n[:, 0, 1, 1].sum()), disk_inside=int(n[:, 1, 1, 1].sum()),
            mass=full.sum(), before=np.average(pct[:, j, 1, 0], weights=full),
            after=np.average(pct[:, j, 1, 1], weights=full)))
    for i, cell in enumerate(cells):
        for j, name in enumerate(['center', 'aperture']):
            rows['blocks'].append(dict(area=region.name, cell=cell, term=name, mass=weights[i],
                                  **dict(zip(CASES, contrast[i, :, 0, 0, j], strict=True))))
    return cells, weights, contrast[:, 0, 0, 0]


def joint(w, x, n):
    """Joint block draws for different normalizations and overlapping sky regions."""
    if np.any(w < 0.) or not np.all(w.sum(axis=0) > 0.):
        raise ValueError('empty region')
    rng = np.random.default_rng(rs.SEED)
    kept, skipped = [], 0
    size = len(w)
    for i in range(0, n, 1200):
        count = rng.multinomial(size, np.full(size, 1./size), size=min(n-i, 1200))
        den = count @ w
        ok = (den > 0.).all(axis=1)
        kept.append((count[ok] @ x) / den[ok])
        skipped += (~ok).sum()
    if skipped > n // 100:
        raise ValueError('insufficient overlap for inference')
    return np.concatenate(kept), skipped


def tests(panels, scale):
    blocks = [g.r.region(k, *scale) for k, w, y in panels]
    cells = np.unique(np.concatenate(blocks))
    wt = np.zeros((len(cells), 4))
    data = np.zeros_like(wt)
    for j, (key, (_, w, y)) in enumerate(zip(blocks, panels, strict=True)):
        idx = np.searchsorted(cells, key)
        np.add.at(wt[:, 2*j:2*j+2], idx, w[:, None])
        np.add.at(data[:, 2*j:2*j+2], idx, y)
    obs = data.sum(axis=0) / wt.sum(axis=0)
    draws, missed = joint(wt, data, g.m.REPS)
    lo, hi = np.percentile(draws, [2.5, 97.5], axis=0)
    p = rs.sign(data / np.linalg.norm(data, axis=0), n=g.m.SIGNS)
    adjusted = rs.holm(p)
    out = []
    for i in range(4):
        mask = wt[:, i] > 0.
        value, err, loo = rs.summarize(wt[mask, i], data[mask, i])
        np.testing.assert_allclose(obs[i], value)
        out.append(dict(area=SCENARIOS[i//2][0], term=['center', 'aperture'][i%2],
                   width=scale[0], offset=scale[1], blocks=mask.sum(), union=len(cells),
                   missing=missed, value=value, se=err, lo=lo[i], hi=hi[i],
                   minimum=loo.min(), maximum=loo.max(), p=p[i], holm=adjusted[i]))
    return out


def run():
    rnd = s.combined()
    gal = s.galaxies()
    rows = {k: [] for k in ['parts', 'main', 'support', 'blocks', 'test']}
    panels = [measure(intersect(gal, rnd, spec), rows) for spec in SCENARIOS]
    for scale in m.GRIDS:
        rows['test'].extend(tests(panels[:2], scale))
    for key, data in rows.items():
        s.write(key, data)
    print(pd.DataFrame(rows['test'][:4]).to_string(index=False))


if __name__ == '__main__':
    run()
