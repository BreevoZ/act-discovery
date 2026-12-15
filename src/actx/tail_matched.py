"""Z141. Common-pixel shape tests, null responses and power diagnostics."""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from . import tail_matched_sums as b, tail_window_test as h

t, s, z, rank, y = h.t, h.s, h.z, h.rank, h.y
SEED = y.SEED
PRIMARY = 'y4_broad', 'k_mv'
COMPONENTS = ['y4_broad','k_mv','k_pol','k_tt','k_curl','k_diff']
ALT = [(k, 'k_mv') for k in ['cib4_broad','triple_broad','tsznull_broad','y4_21']] + [
       ('y4_broad', k) for k in ['k_ideal','k_mv_raw','k_mv_800','k_mv_1500','k_tt','k_pol','mv_low']] + [
       ('y4_21','mv_low')]
INJECTIONS = [('null', 0., 0.), ('weak', .5, .5), ('old', 1., 1.), ('twice', 2., 2.),
              ('four', 4.,4.), ('weak_y',.5,1.), ('weak_k',1.,.5), ('strong_k',1.,4.),
              ('null_y',0.,1.), ('null_k',1.,0.)]
TRIALS = 1999


def indices(fields):
    return [2*b.FIELDS.index(k)+i for k in fields for i in range(2)]


def nonzero(val, draws):
    if val.shape != (2,) or not np.isfinite(draws).all() or draws.shape[1] != len(val):
        raise ValueError('pair')
    cov = np.cov(draws.T)
    if np.linalg.eigvalsh(cov)[0] <= 0.:
        raise ValueError('degenerate')
    distance = rank.radius(val, draws, cov)
    q = val@np.linalg.solve(cov, val)
    return dict(statistic=q, upper=chi2.sf(q, 2), boot=(1.+np.sum(distance>=q))/(len(draws)+1.),
                critical=np.quantile(distance,.95,method='higher'), x0=val[0], x1=val[1],
                v00=cov[0,0], v01=cov[0,1], v11=cov[1,1])


def test_components(point, draws, labels, rows):
    family = []
    for field in COMPONENTS:
        cols = indices([field])
        family.append(dict(**labels, field=field, **nonzero(point[cols], draws[:,cols])))
    h.adjust(family,expected=6)
    rows['null'].extend(family)


def increments(p, cloud, key, rows):
    pairs = p.reshape(-1,2)
    changes = cloud.reshape(len(cloud),-1,2)
    for j, name in enumerate(b.FIELDS):
        pt = pairs[j]
        d = changes[:,j]
        val = np.r_[pt, pt[1]-pt[0]]
        samples = np.column_stack([d, d[:,1]-d[:,0]])
        se, crit, lo, hi = t.simultaneous(val, samples)
        for i, kind in enumerate(y.METRICS):
            rows['increments'].append(dict(**key,field=name,metric=kind,value=val[i],
                       se=se[i],critical=crit,lo=lo[i],hi=hi[i]))


def injection(point, draws, trials=TRIALS):
    """Fixed empirical errors. Inject the original disagreement and vary its amplitude."""
    ref = pd.read_csv(z.ROOT/'results/tail_shape_rank.csv')
    old = ref.query('tag=="act" and cut=="all" and left=="y4_21" and right=="mv_low" and width==6').iloc[0]
    x = np.array([old['x'+str(j)] for j in range(4)])
    cov = np.cov(draws.T)
    centered = draws-point
    strict = np.quantile(rank.radius(point,draws,cov),.95,method='higher')
    out = []
    for tag,fy,fk in INJECTIONS:
        value = x*np.repeat([fy,fk],2)
        minimum = rank.profile(value,cov)[0]['minimum']
        # The same bootstrap residuals are used for every injected signal.
        statistic = np.array([rank.profile(u,cov,check=False)[0]['minimum'] for u in centered[:trials]+value])
        for method, threshold in [('projected',rank.LEVEL),('full',strict)]:
            f = np.mean(statistic > threshold)
            out.append(dict(tag=tag,fy=fy,fk=fk,minimum=minimum,method=method,critical=threshold,
                            trials=len(statistic),rejection=f,mcse=np.sqrt(f*(1.-f)/len(statistic))))
    return out

def analyze(levels, table, tag, area, grid, rows):
    groups = t.assignment(levels)[0]
    filt = (groups == s.v.REGIONS.index(area)) | (area == 'joint')
    raw = y.matrix(table)*filt[:,None]
    blocks = z.collapse(levels,grid,raw,groups)
    point, draws, count = h.bootstrap(blocks)
    key = dict(sample=tag,area=area,width=grid[0],offset=grid[1])
    rows['coverage'].append(dict(**key,n=count,first=(blocks[0][:,0]>0.).sum(),second=(blocks[1][:,0]>0.).sum(),
                   mass=raw[:,0].sum(),usable=point is not None))
    if point is None:
        return
    test_components(point,draws,key,rows)
    if grid == h.STD:
        increments(point,draws,key,rows)
    comparisons = [PRIMARY]+(ALT if grid == h.STD else [])
    for pair in comparisons:
        k = indices(pair)
        stats = h.stats(point[k],draws[:,k],'shape')
        stats['degrees'] = rank.profile(point[k],np.cov(draws[:,k].T),check=False)[0]['degrees']
        rows['test'].append(dict(**key,left=pair[0],right=pair[1],**stats))
        if tag=='cap' and area=='joint' and grid==h.STD and pair==PRIMARY:
            rows['injection'].extend(injection(point[k],draws[:,k]))


def consistency(rows):
    old = pd.read_csv(z.ROOT/'results/tail_window_test.csv')
    prev = old.query('width==6 and mode=="shape"').set_index('left')
    table = pd.DataFrame(rows['effects']).set_index(['sample','area','field','metric'])
    for row in rows['test']:
        if row['sample']=='center' and row['area']=='joint' and row['width']==6:
            if row['left']=='y4_broad' and row['right']=='mv_low':
                np.testing.assert_allclose(row['statistic'],prev.loc['y4_broad'].statistic,atol=1.e-9)
        for j in range(4):
            field = row['left'] if j<2 else row['right']
            v = table.loc[row['sample'],row['area'],field,y.METRICS[j%2]].value
            np.testing.assert_allclose(row[f'x{j}'], v, atol=1.e-10)


def run():
    d = b.fetch()
    levels = 2*d['blocks']
    rows = {k:[] for k in ['coverage','increments','test','null','injection','effects']}
    for sample in b.TAGS:
        table = d[sample][0]
        for area in s.v.REGIONS:
            h.effects(levels,table,b.FIELDS,area,rows,sample)
            for grid in (t.m.GRIDS if area=='joint' else [h.STD]):
                analyze(levels,table,sample,area,grid,rows)
    consistency(rows)
    for k, table in rows.items():
        b.write(k,table)
    test = pd.DataFrame(rows['test'])
    print(test.query('area=="joint" and left=="y4_broad" and right=="k_mv"')[
          ['sample','width','offset','statistic','upper','boot','degrees']].to_string(index=False))
    print(pd.DataFrame(rows['null']).query('area=="joint" and sample=="cap" and width==6')[
          ['field','x0','x1','statistic','upper_holm','boot_holm']].to_string(index=False))


if __name__ == '__main__':
    run()
