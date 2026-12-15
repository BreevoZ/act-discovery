"""Z139. A paired test of scale dependence in the microwave product difference."""
import numpy as np
import pandas as pd

from . import tail_window_test as h
from .compact import write_csv

s, a, t, z, tc = h.s, h.a, h.t, h.z, h.tc
PROD = ['cib4', 'triple']
ANGLES = ['21', 'broad', 'difference']
METRICS = ['direct', 'd21', 'd32', 'unit', 'curve', 'small', 'large']
FAMILY = 3
SEED = 5086376


def difference_maps(x, fields):
    """Linear contrasts with map subtraction before the scale subtraction."""
    def select(f):
        return x[..., 1+fields.index(f)]
    out = np.empty(x.shape[:-1]+(len(PROD), 3))
    for j, key in enumerate(PROD):
        for k, suffix in enumerate(ANGLES[:2]):
            out[..., j, k] = select(key+'_'+suffix)-select('y4_'+suffix)
        out[..., j, 2] = out[..., j, 0]-out[..., j, 1]
        ref = select(key+'_21')-select(key+'_broad')-(select('y4_21')-select('y4_broad'))
        np.testing.assert_allclose(out[..., j, 2], ref, atol=1.e-11)
    return out


def matrix(x, fields=a.FIELDS):
    if x.ndim != 3 or x.shape[1:] != (len(tc.TERMS), len(fields)+1):
        raise ValueError('Z138 summaries')
    v = x[:, [tc.TERMS.index(k) for k in METRICS]]
    y = difference_maps(v, fields)
    np.testing.assert_allclose(y[:, 0], y[:, 5]+y[:, 6], atol=1.e-10)
    np.testing.assert_allclose(y[:, 4], y[:, 2]-y[:, 1], atol=1.e-10)
    return np.concatenate([v[..., :1], y.reshape(len(x), len(METRICS), -1)], axis=2).reshape(len(x), -1)


def estimate(raw):
    x = raw.reshape(len(raw), len(METRICS), 7)
    if np.any(x[..., 0] <= 0.):
        raise ValueError('missing support')
    return (x[..., 1:]/x[..., :1]).reshape(len(x), len(METRICS), len(PROD), len(ANGLES))


def simultaneous(point, draws):
    """Bootstrap max over all axes of the selected family."""
    x = np.asarray(point)
    if x.shape != draws.shape[1:]:
        raise ValueError('unpaired')
    se, q, lo, hi = t.simultaneous(x.ravel(), draws.reshape(len(draws), -1))
    return se.reshape(x.shape), q, lo.reshape(x.shape), hi.reshape(x.shape)


def run_grid(values, labels, grid, sample, cut, area, rows):
    fold = t.assignment(labels)[0]
    use = (fold == s.v.REGIONS.index(area)) | (area == 'joint')
    blocks = z.collapse(labels, grid, values*use[:,None], fold)
    total = sum(v.sum(axis=0) for v in blocks)
    reps = z.boot(blocks, seed=SEED)
    keep = np.all(reps[:, ::7]>0., axis=1)
    leave = np.vstack([total-x for x in blocks])
    ok = np.all(leave[:, ::7]>0., axis=1)
    meta = dict(sample=sample, cut=cut, area=area, width=grid[0], offset=grid[1])
    rows['support'].append(dict(**meta, draws=keep.sum(), missing=(~keep).sum(), invalid_deletion=(~ok).sum(),
                                  positive=sum((x[:, 7]>0.).sum() for x in blocks)))
    if keep.mean() < .99 or not ok.all():
        return
    point = estimate(total[None])[0]
    cloud = estimate(reps[keep])
    loo = estimate(leave)
    for name, start, stop in [('main',0,FAMILY), ('extra',FAMILY,len(METRICS))]:
        if start and grid != h.STD:
            continue
        selected = slice(start, stop)
        val = point[selected]
        draws = cloud[:, selected]
        se, critical, lo, hi = simultaneous(val, draws)
        maximum = np.max(abs((draws-val)/se), axis=(1,2,3))
        for j, metric in enumerate(METRICS[selected]):
            for k, prod in enumerate(PROD):
                lower, upper = lo[j,k], hi[j,k]
                if lower[0] > 0. and upper[1] < 0. or upper[0] < 0. and lower[1] > 0.:
                    decision = 'opposite'
                elif lower[2] > 0. or upper[2] < 0.:
                    decision = 'different'
                else:
                    decision = 'neither'
                for l, window in enumerate(ANGLES):
                    i = j,k,l
                    p = (1.+(maximum >= abs(val[i]/se[i])).sum())/(1.+len(draws))
                    other = loo[:, j+start, k, l]
                    rows[name].append(dict(**meta, metric=metric, product=prod, window=window, value=val[i],
                           se=se[i], critical=critical, lo=lo[i], hi=hi[i], adjusted=p, decision=decision,
                           minimum=other.min(), maximum=other.max()))
                if name == 'main':
                    cov = np.cov(draws[:, j, k, :2].T)
                    np.testing.assert_allclose(cov.trace()-2.*cov[0,1], se[j, k, 2]**2, rtol=1.e-10)
                    rows['correlation'].append(dict(**meta, metric=metric, product=prod,
                                  v00=cov[0,0], v01=cov[0,1], v11=cov[1,1],
                                  rho=cov[0,1]/np.prod(se[j,k,:2])))

def verify(rows):
    effects = pd.read_csv(z.ROOT/'results/tail_window_effects.csv').set_index(
                       ['sample','area','metric','field'])
    for row in rows['main']+rows['extra']:
        if row['width'] != 6 or row['cut'] != 'all':
            continue
        def value(key):
            def field(r):
                idx = row['sample'], row['area'], row['metric'], key+'_'+r
                return effects.loc[idx].value
            if row['window'] == 'difference':
                return field('21') - field('broad')
            return field(row['window'])
        np.testing.assert_allclose(row['value'], value(row['product'])-value('y4'), atol=1.e-11)


def run():
    data = a.fetch()
    labels = 2*data['blocks']
    rows = {k:[] for k in ['support','main','extra','correlation']}
    for sample in a.TAGS:
        for i, cut in enumerate(s.CUTS):
            if sample != 'both' and i:
                continue
            values = matrix(data[sample][i])
            for area in (s.v.REGIONS if i==0 else ['joint']):
                main = i==0 and area=='joint' and sample=='both'
                for scale in (t.m.GRIDS if main else [h.STD]):
                    run_grid(values, labels, scale, sample, cut, area, rows)
    verify(rows)
    for k, records in rows.items():
        write_csv(z.ROOT/('results/tail_scale_'+k+'.csv'), pd.DataFrame(records))
    main = pd.DataFrame(rows['main']).query('sample=="both" and area=="joint" and cut=="all" and width==6')
    print(main[['product','metric','window','value','se','lo','hi','decision']].to_string(index=False))


if __name__ == '__main__':
    run()
