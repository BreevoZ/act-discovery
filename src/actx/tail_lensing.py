"""Z135. Predict completeness curvature and tail dominance on external lensing sky."""
import numpy as np
import pandas as pd
from scipy.stats import t as student

from . import tail_lensing_sums as s
from .inference import holm
from .shift_stream import max_test
from .compact import write_csv

p, tc = s.p, s.tc
MAIN = ['d32', 'curve', 'dominance']
SEED = 571604
DRAWS = 65536


def write(key, rows):
    write_csv(p.OUT/('tail_lensing_' + key + '.csv'), pd.DataFrame(rows))


def geographic(blocks, x, fields, keys, multiple=False):
    valid = x[:, 0] > 0.
    q = x[valid]
    if len(q) < 3:
        return [], None
    mass = q[:, 0]
    y, h, deleted = p.r.location(q[:, 1:]/mass[:, None], mass)
    rows = list(p.r.measure(keys, fields, y, h, blocks[valid], deleted, multiple))
    sigma = np.linalg.norm(h, axis=0)*np.sqrt(len(h)/(len(h)-1.))
    # The native 6 degree cells must retain their identities under sky regrouping.
    if not rows or rows[0]['regions'] != len(q):
        raise ValueError('invalid sky cell codes')
    np.testing.assert_allclose([r['se'] for r in rows[:len(fields)]], sigma, atol=1.e-14)
    a = np.zeros((len(x), len(fields)))
    a[valid] = np.divide(h, sigma, out=np.zeros_like(h), where=sigma > 0.)
    return rows, a


def positive_test(score, observed, draws=DRAWS, seed=SEED):
    """Use a single sign per sky cell across all hypotheses. Positive alternatives."""
    if not np.isfinite(score).all() or not np.isfinite(observed).all():
        raise ValueError('invalid scores')
    rng = np.random.default_rng(seed)
    exceed = np.zeros(len(observed))
    mx = np.empty(draws)
    for start in range(0, draws, 1024):
        part = mx[start:start+1024]
        signs = 2*rng.integers(0, 2, size=(len(part), len(score)), dtype=np.int8)-1
        tstar = signs @ score
        exceed += (tstar >= observed).sum(axis=0)
        part[:] = tstar.max(axis=1)
    adj = (mx[:, None] >= observed).sum(axis=0)
    return (exceed+1.)/(1.+draws), (adj+1.)/(1.+draws), np.quantile(mx, .95)


def infer(data, rows, scores):
    tests = pd.DataFrame(data)
    tests = tests[(tests.tag == 'lrg') & (tests.cut == 'all') & (tests.field == 'MV_low') &
                  tests.metric.isin(MAIN)].copy()
    for (width, offset), part in tests.groupby(['width', 'offset']):
        t = part.set_index('metric').loc[MAIN].reset_index()
        t['directed'] = student.sf(t.t, t.regions-1)
        t['holm'] = holm(t.directed)
        if width == 6:
            a = np.column_stack([scores[k] for k in MAIN])
            t['sign'], t['max_p'], t['q95'] = positive_test(a, t.t.values)
            t['draws'] = DRAWS
        rows['test'].extend(t.to_dict('records'))


def describe(tag, data, rows):
    scores = {}
    for j, cut in enumerate(s.CUTS):
        x, info = data['total'][j], data['meta'][j]
        n = dict(zip(tc.META, info.sum(axis=0), strict=True))
        for k in ['unit', 'curve', 'four_curve']:
            w = x[:, tc.TERMS.index(k), 0]
            n.update({k+'_weight': w.sum(), k+'_cells': (w > 0).sum(),
                      k+'_eff': w.sum()**2 / (w@w) if w.any() else 0.})
        rows['support'].append(dict(tag=tag, cut=cut, **n))
        for k, name in enumerate(tc.TERMS):
            part, score = geographic(data['blocks'], x[:, k], s.FIELDS,
                          dict(tag=tag, cut=cut, metric=name), cut=='all' and name in MAIN)
            rows['effects'].extend(part)
            if tag == 'lrg' and cut == 'all' and name in MAIN:
                scores[name] = score[:, 0]
    if tag == 'lrg':
        infer(rows['effects'], rows, scores)
    # Compact, geographically paired inputs to the primary estimates.
    for b, block in enumerate(data['blocks']):
        info = data['meta'][0, b]
        if not info[0]:
            continue
        row = dict(tag=tag, cell=block, **dict(zip(tc.META, info, strict=True)))
        for k, label in enumerate(tc.TERMS):
            raw = data['total'][0, b, k]
            row[label+'_sum'] = raw[1]
            if label in ['unit', 'curve', 'four_curve']:
                row[label+'_weight'] = raw[0]
        rows['cells'].append(row)

def shifted(tag, item, shift, rows, scores):
    total = item['total'][0]
    for name in MAIN + ['d21', 'direct']:
        x = total[:, tc.TERMS.index(name)]
        both = np.column_stack([x, x[:, 2]-x[:, 1]])
        table, score = geographic(item['blocks'], both, s.COLS+['difference'],
                              dict(tag=tag, shift=shift, metric=name))
        for row in table:
            rows['shift'].append(row)
            if row['field'] == 'offset':
                scores.append((row, item['blocks'], score[:, 0]))


def displaced(scores):
    blocks = np.unique(np.concatenate([x[1] for x in scores]))
    total = np.zeros((len(blocks), len(scores)))
    t = np.empty(len(scores))
    for j, (row, key, score) in enumerate(scores):
        total[np.searchsorted(blocks, key), j] = score
        t[j] = row['t']
    prob, q = max_test(total, t, DRAWS, seed=SEED+1)
    for (row, _, _), val in zip(scores, prob, strict=True):
        row.update(max_p=val, q95=q[2])


def verify(rows):
    """All regional sums can reconstruct the main estimates independently."""
    data = pd.DataFrame(rows['cells'])
    for row in rows['test']:
        if row['width'] != 6:
            continue
        d = data[data.tag == 'lrg']
        k = 'unit' if row['metric'] == 'dominance' else 'curve'
        q = d[k+'_weight'].values
        y = d[row['metric']+'_sum'].values
        val = y.sum()/q.sum()
        n = (q > 0.).sum()
        err = np.sqrt(np.sum((y-val*q)**2) * n/(n-1.))/q.sum()
        np.testing.assert_allclose([row['value'], row['se']], [val, err], atol=1.e-12)


def run():
    rows = {key: [] for key in ['support', 'effects', 'test', 'cells', 'shift']}
    spec = s.version()
    scores = []
    for tag in s.TAGS:
        describe(tag, s.fetch(tag, 0, spec), rows)
        for shift in s.SHIFTS:
            shifted(tag, s.fetch(tag, shift, spec), shift, rows, scores)
    displaced(scores)
    verify(rows)
    for k, data in rows.items():
        write(k, data)
    print(pd.DataFrame(rows['test'][:3])[['metric', 'value', 'se', 'directed', 'holm', 'max_p']].to_string(index=False))


if __name__ == '__main__':
    run()
