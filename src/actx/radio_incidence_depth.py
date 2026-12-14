"""Z130c. Deep versus shallow DESI coverage on common sky-cell masses."""
import numpy as np
import pandas as pd

from . import radio_incidence_offsets as d

z, m, t = d.z, d.m, d.t
MODES = ['unit', 'catalogue', 'change']
SIDES = ['shallow', 'deep', 'gradient']


def match(levels, mass, outcomes):
    """Compress both coverage classes into a single cell with one common weight."""
    if not np.array_equal(np.unique(levels), levels) or (mass < 0.).any():
        raise ValueError('sky keys or masses')
    cells, idx = np.unique(levels // 2, return_inverse=True)
    sub = levels % 2
    w = np.zeros((len(cells), 2))
    w[idx, sub] = mass
    x = np.zeros((len(cells), 2) + outcomes.shape[1:])
    x[idx, sub] = outcomes
    h = np.zeros(len(cells))
    good = (w > 0.).all(axis=1)
    h[good] = 2. / (1. / w[good]).sum(axis=1)
    x[~good] = 0.
    return cells, h, np.concatenate([x, x[:, 1:] - x[:, :1]], axis=1)


def prepare(data):
    design = z.prepare(data, 'paired', 'A', False, False)
    old = pd.read_csv(z.ROOT / 'results' / 'radio_incidence_offsets_profile.csv')
    table = m.arrays(data)
    by = []
    for tag in ['pair', 'weighted']:
        good, v = d.endpoint(table[m.CASES.index(tag)], design.mass)
        np.testing.assert_equal(good, design.mass > 0.)
        x = v[:, :, 2]
        for area, clip in [('all', good), ('shallow', data.levels % 2 == 0), ('deep', data.levels % 2 == 1)]:
            val = d.estimate(data.levels, design.mass, good & clip, x)[0]
            prev = old[(old.control == tag) & (old.area == area)]
            y = prev.pivot(index='contrast', columns='radius', values='value')
            np.testing.assert_allclose(val, y.loc[z.LABELS, m.EDGES].values, atol=2.e-12, rtol=0.)
        by.append(x)
    base = pd.read_csv(z.ROOT / 'results' / 'radio_incidence_offsets_support.csv')
    for j, tracer in enumerate(['A', 'E', 'R']):
        old_n, = base[(base.control == 'pair') & (base['sample'] == tracer)].total
        np.testing.assert_equal(table[m.CASES.index('pair'), good, j, 0].sum(), old_n)
    both = np.stack([*by, by[1] - by[0]], axis=1)
    return match(data.levels, design.mass, both)


def run():
    cells, mass, x = prepare(t.inputs())
    levels = 2 * cells
    active = mass > 0.
    fold = t.assignment(levels)[0]
    summaries = []
    idx, = np.flatnonzero(m.EDGES == 126.)
    main = x[:, 2, :, 3:, idx].transpose(0, 2, 1)
    tests = d.test(levels, mass, active, main, z.LABELS[3:], MODES)
    for row in tests:
        row['weights'] = row.pop('radius')
    for area, use, w in [('all', active, mass), ('middle', active & (fold == 0), mass),
                         ('outer', active & (fold == 1), mass), ('equal', active, active.astype(float))]:
        value, se, low, high = d.estimate(levels, w, use, x)
        np.testing.assert_allclose(value[2], value[1] - value[0], atol=1.e-13)
        np.testing.assert_allclose(value[:, 2], value[:, 1] - value[:, 0], atol=1.e-13)
        np.testing.assert_allclose(value[:, :, 5], value[:, :, 3] - value[:, :, 4], atol=1.e-13)
        for i, side in enumerate(SIDES):
            for j, mode in enumerate(MODES):
                for k, contrast in enumerate(z.LABELS):
                    for r, edge in enumerate(m.EDGES):
                        at = i, j, k, r
                        summaries.append(dict(area=area, cells=int(use.sum()),
                            effective=w[use].sum()**2 / np.sum(w[use]**2), side=side, weights=mode,
                            contrast=contrast, radius=edge, value=value[at], se=se[at],
                            minimum=low[at], maximum=high[at]))
    z.write('depth_test', tests)
    z.write('depth_profile', summaries)
    print(pd.DataFrame(tests[:9]).to_string(index=False))


if __name__ == '__main__':
    run()
