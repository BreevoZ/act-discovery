"""Z140. Two fixed sign predictions and the response in other bands."""
import numpy as np
import pandas as pd

from . import tail_transfer_sums as q, tail_scale as scale

s, t, z, tc = q.s, q.s.t, q.s.z, q.tc
STD = (6, 0)
SEED = 360271
WINDOWS = ['21', 'broad', 'mid', 'high']
OUTPUT = ['21', 'broad', 'difference', 'mid', 'mid_minus_broad', 'high']
SCOPES = [*q.SAMPLES, 'outside_minus_paired']
CUTS = [*q.RADIO, 'veto_minus_all']


def linear(x, fields=q.FIELDS, product='cib4'):
    """Input is [cell, mass and field sums]. Return a vector including one mass."""
    if x.shape != (len(x), len(fields)+1):
        raise ValueError('fields')
    a = []
    for window in WINDOWS:
        i = lambda k: 1+fields.index(k+'_'+window)
        a.append(x[:, i(product)]-x[:, i('y4')])
    return np.column_stack([x[:, 0], *a])


def responses(x):
    return np.stack([x[...,0], x[...,1], x[...,0]-x[...,1], x[...,2],
                     x[...,2]-x[...,1], x[...,3]], axis=-1)


def estimate(x, compare):
    # Per selection and radio cut first take a ratio. Then form paired differences.
    y = x.reshape(len(x), -1, 2, 5)
    if np.any(y[..., 0] <= 0.):
        raise ValueError('missing mass')
    u = y[..., 1:]/y[..., :1]
    if compare:
        if u.shape[1] != 2:
            raise ValueError('expect two samples')
        v = u[:, 1]-u[:, 0]
    else:
        if u.shape[1] != 1:
            raise ValueError('expect one sample')
        v = u[:, 0]
    return responses(np.stack([v[:,0], v[:,1], v[:,1]-v[:,0]], axis=1))


def prediction(lo, hi):
    if not np.all(lo < hi) or lo.shape != (3,):
        raise ValueError('intervals')
    if lo[0] > 0. and hi[1] < 0.:
        return 'both'
    if lo[0] > 0.:
        return 'small'
    if hi[1] < 0.:
        return 'broad'
    return 'none'


def interval(meta, label, key, point, draws, leaves, rows):
    x = point[key]
    cloud = draws[(slice(None),)+key]
    se, crit, lo, hi = scale.simultaneous(x, cloud)
    d = np.max(abs((cloud-x)/se).reshape(len(cloud),-1), axis=1)
    columns = np.arange(len(OUTPUT))[key[1]]
    indices = np.atleast_1d(np.arange(3)[key[0]])
    if label == 'primary':
        verdict = prediction(lo,hi)
    else:
        verdict = 'diagnostic'
    for j, (a,b) in enumerate((i,l) for i in indices for l in columns):
        y = x.ravel()[j]
        p = (1.+(d>=abs(y/se.ravel()[j])).sum())/(1.+len(d))
        rows[label].append(dict(**meta, cut=CUTS[a], window=OUTPUT[b], value=y, se=se.ravel()[j],
              critical=crit, lo=lo.ravel()[j], hi=hi.ravel()[j], p_adj=p,
              minimum=leaves[:,a,b].min(), maximum=leaves[:,a,b].max(), result=verdict))
    return verdict


def analyze(levels, data, area, sample, grid, rows):
    fold = t.assignment(levels)[0]
    keep = (fold == s.v.REGIONS.index(area)) | (area=='joint')
    compare = sample == SCOPES[-1]
    source = [0, 1] if compare else [q.SAMPLES.index(sample)]
    raw = np.column_stack([linear(data[j,i,:,tc.TERMS.index('direct')]) for j in source for i in range(2)])
    groups = z.collapse(levels, grid, raw*keep[:,None], fold)
    total = sum(x.sum(axis=0) for x in groups)
    draws = z.boot(groups, seed=SEED)
    leave = np.vstack([total-x for x in groups])
    used = (draws[:, ::5]>0.).all(axis=1)
    eligible = (leave[:, ::5]>0.).all(axis=1)
    meta = dict(sample=sample, area=area, width=grid[0], offset=grid[1])
    rows['coverage'].append(dict(**meta, n=used.sum(), dropped=(~used).sum(), failures=(~eligible).sum(),
                first=(groups[0][:, 0]>0.).sum(), second=(groups[1][:, 0]>0.).sum()))
    if used.mean() < .99 or not eligible.all():
        return
    p = estimate(total[None], compare)[0]
    v = estimate(draws[used], compare)
    u = estimate(leave, compare)
    if sample == 'outside' and area == 'joint':
        interval(meta, 'primary', (0,slice(3)), p,v,u,rows)
    else:
        interval(meta, 'auxiliary', (0,slice(3)), p,v,u,rows)
    interval(meta, 'bands', (0,slice(3,6)), p,v,u,rows)
    if grid == STD:
        interval(meta, 'radio', (slice(1,3),slice(6)), p,v,u,rows)
    for k in range(2):
        cov = np.cov(v[:,k].T)
        rows['covariance'].append(dict(**meta, cut=CUTS[k],
                      **{f'v{i}{j}':cov[i,j] for i in range(6) for j in range(i,6)}))

def summarize(levels, data, rows):
    for j, sample in enumerate(q.SAMPLES):
        for k, cut in enumerate(q.RADIO):
            tab = data[j,k]
            groups = z.collapse(levels, STD, tab.reshape(len(tab),-1))
            def means(x):
                y = x.reshape(len(x),len(tc.TERMS),len(q.FIELDS)+1)
                return s.v.ratio(y[...,1:],y[...,:1])
            p,e,u = z.leave(groups,means)
            for m, key in enumerate(tc.TERMS):
                for i, field in enumerate(q.FIELDS):
                    rows['effects'].append(dict(sample=sample, cut=cut, field=field, metric=key,
                                         value=p[m,i], se=e[m,i], minimum=u[:,m,i].min(), maximum=u[:,m,i].max()))


def verify(rows):
    previous = pd.read_csv(z.ROOT/'results/tail_scale_main.csv')
    ref = previous.query('cut=="all" and sample=="both" and area=="joint" and product=="cib4" and metric=="direct" and width==6')
    ref = ref.set_index('window')
    new = pd.DataFrame(rows['effects']).set_index(['sample','cut','field','metric'])
    for key in ['primary','auxiliary','bands','radio']:
        for row in rows[key]:
            if row['area'] != 'joint' or row['width'] != 6:
                continue
            sample, cut, field = row['sample'], row['cut'], row['window']
            if sample == 'paired' and cut == 'all' and field in ref.index:
                np.testing.assert_allclose(row['value'], ref.loc[field].value, atol=1.e-11)
            def expected(tag):
                def raw(flag):
                    def x(name, aperture):
                        return new.loc[tag,flag,name+'_'+aperture,'direct'].value
                    v = np.array([x('cib4',r)-x('y4',r) for r in WINDOWS])
                    return responses(v)[OUTPUT.index(field)]
                return raw(cut) if cut in q.RADIO else raw('veto')-raw('all')
            test = expected(sample) if sample in q.SAMPLES else expected('outside')-expected('paired')
            np.testing.assert_allclose(row['value'], test, atol=1.e-10)


def run():
    d = q.fetch()
    levels = 2*d['blocks']
    rows = {k:[] for k in ['effects','coverage','primary','auxiliary','bands','radio','covariance']}
    summarize(levels, d['values'], rows)
    for sample in SCOPES:
        for area in s.v.REGIONS:
            for scale_ in (t.m.GRIDS if area=='joint' else [STD]):
                analyze(levels, d['values'], area, sample, scale_, rows)
    verify(rows)
    for k, records in rows.items():
        q.b.write(k, records)
    print(pd.DataFrame(rows['primary'])[['width','offset','window','value','lo','hi','result']].to_string(index=False))


if __name__ == '__main__':
    run()
