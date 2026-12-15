"""Z142. Resolve the full response into paired contributions on identical sky."""
import numpy as np
import pandas as pd

from . import tail_matched as m
from .compact import write_csv
from .radio_completeness_levels import fieller

t, z, s, b, h = m.t, m.z, m.s, m.b, m.h
SEED = 43290618
SCIENCE = ['y4_broad', 'k_mv', 'y4_21', 'mv_low']
TEST = ['y4_21','y4_broad','cib4_broad','triple_broad','k_mv','k_tt','k_pol','k_curl','k_diff']
FIELDS = TEST+['mv_low']
PAIRS = [(0,1), (2,3), (2,0), (3,1)]
METRICS = ['small','large','dominance']


def matrix(x):
    sel = [1+b.FIELDS.index(k) for k in FIELDS]
    def term(name):
        return x[:, s.tc.TERMS.index(name)]
    direct,small,large = [term(k) for k in ['direct','small','large']]
    np.testing.assert_array_equal(direct[:,0], small[:,0])
    np.testing.assert_array_equal(direct[:,0], large[:,0])
    np.testing.assert_allclose(small[:,sel]+large[:,sel],direct[:,sel],atol=3.e-8)
    return np.column_stack([direct[:,0], np.stack([small[:,sel],large[:,sel]],-1).reshape(len(x),-1)])


def total(x):
    return x.sum(axis=-1)


def parts(x):
    return np.stack([x[...,0], x[...,1], x[...,1]-x[...,0]], axis=-1)


def confidence(value, samples, terms):
    """Use one bootstrap maximum over all elements on all non-draw axes."""
    err,q,lo,hi = t.simultaneous(value.ravel(),samples.reshape(len(samples),-1))
    score = np.max(abs((samples.reshape(len(samples),-1)-value.ravel())/err),axis=1)
    for k, label in enumerate(terms):
        p = (1.+(score>=abs(value.ravel()[k]/err[k])).sum())/(1.+len(score))
        yield dict(field=label[0],metric=label[1],value=value.ravel()[k],se=err[k],critical=q,
                   lo=lo[k],hi=hi[k],adjusted=p)


def ratio(a, sims):
    x, y = a.sum(), a[1]
    sd = np.column_stack([sims.sum(axis=1),sims[:,1]])
    cov = np.cov(sd.T)
    kind,lo,hi = fieller(x,y,cov)
    if kind == 'bounded':
        for r in (lo,hi):
            v = np.array([-r,1.])
            np.testing.assert_allclose((y-x*r)**2/(v@cov@v), 1.959963984540054**2, rtol=1.e-7)
    return dict(total=x,large=y,fraction=y/x if x else np.nan,kind=kind,lo=lo,hi=hi,
                 v00=cov[0,0],v01=cov[0,1],v11=cov[1,1],nonpositive=(sd[:,0]<=0.).sum())


def analyze(data, tag, region, grid, rows):
    levels = 2*data['blocks']
    fold = t.assignment(levels)[0]
    select = (fold==s.v.REGIONS.index(region)) | (region=='joint')
    x = matrix(data[tag][0])
    groups = z.collapse(levels,grid,x*select[:,None],fold)
    obs, sims, n = h.bootstrap(groups,SEED)
    meta = dict(sample=tag,area=region,width=grid[0],offset=grid[1],draws=n)
    rows['support'].append(dict(**meta, first=(groups[0][:,0]>0.).sum(), second=(groups[1][:,0]>0.).sum(),
                               usable=obs is not None))
    if obs is None:
        return
    val = obs.reshape(-1,2)
    d = sims.reshape(n,-1,2)
    for item in confidence(total(val[:-1]), total(d[:,:-1]), [(k,'direct') for k in TEST]):
        rows['total'].append(dict(**meta,**item))
    for field in FIELDS:
        j = FIELDS.index(field)
        rows['share'].append(dict(**meta,field=field,**ratio(val[j],d[:,j])))
    cols = [FIELDS.index(k) for k in SCIENCE]
    labels = [(f,k) for f in SCIENCE for k in METRICS]
    for item in confidence(parts(val[cols]),parts(d[:,cols]), labels):
        rows['terms'].append(dict(**meta,**item))
    family = []
    for j,k in PAIRS:
        pair = [cols[j],cols[k]]
        stats = h.stats(val[pair].ravel(),d[:,pair].reshape(n,4),'shape')
        family.append(dict(**meta,left=SCIENCE[j],right=SCIENCE[k],**stats))
    h.adjust(family,expected=4)
    rows['test'].extend(family)

def verify(rows):
    prev = pd.read_csv(z.ROOT/'results/tail_matched_effects.csv')
    ref = prev.set_index(['sample','area','field','metric'])
    for k in ['total','terms']:
        for row in rows[k]:
            item = ref.loc[row['sample'],row['area'],row['field'],row['metric']]
            np.testing.assert_allclose(row['value'],item.value,atol=1.5e-10)
    for row in rows['share']:
        key = row['sample'],row['area'],row['field']
        np.testing.assert_allclose(row['total'],ref.loc[(*key,'direct')].value,atol=1.5e-10)
        np.testing.assert_allclose(row['large'],ref.loc[(*key,'large')].value,atol=1.5e-10)


def run():
    data = b.fetch()
    rows = {k:[] for k in ['total','share','terms','test','support']}
    for tag in b.TAGS:
        for reg in s.v.REGIONS:
            for grid in (t.m.GRIDS if reg=='joint' else [h.STD]):
                analyze(data,tag,reg,grid,rows)
    verify(rows)
    for k, table in rows.items():
        write_csv(z.ROOT/('results/tail_composition_'+k+'.csv'),pd.DataFrame(table))
    for k, cols in [('total',['field','value','se','lo','hi','adjusted']),
                    ('test',['left','right','statistic','upper_holm','boot_holm'])]:
        print(pd.DataFrame(rows[k]).query('sample=="cap" and area=="joint" and width==6')[cols].to_string(index=False))


if __name__ == '__main__':
    run()
