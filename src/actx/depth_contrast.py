"""Z7a. Compare assignment depth on common sky and redshift support."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import random_lensing as rl, dipole_regions as regions
from .compact import write_csv
from .inference import holm

OUT = regions.g.OUT
KEYS = ['block', 'cap', 'upper']
VARIANTS = dict(main={}, dense=dict(min_gal=100), two=dict(deep=2),
                low=dict(half=0), high=dict(half=1))
BASE = ['M', 'U', 'W']
NUM = 65536
SEED = 725910


def matched(data, tag, fields, deep=3, min_gal=30, half=None, min_rand=100, min_block=300):
    """One row per depth pair. Pool random redshifts and avoid counting them twice."""
    cols = ['n', 'exposure'] + fields
    d = data[(data.tile==1) | (data.tile>=deep)].copy()
    if deep not in (2, 3) or tag not in ['elg', 'lrg']:
        raise ValueError('depth or survey')
    d['arm'] = np.where(d.tile==1, 'A', 'B')
    parts = {}
    for name, group in [(tag, KEYS), ('random', KEYS[:2])]:
        tab = d[d.tag==name].groupby(group+['arm','scheme'])[cols].sum()
        sub = {}
        for arm in ['A','B']:
            for scheme,code in zip(rl.SCHEMES, ('raw','pub','mark')):
                t = tab.xs((arm, scheme), level=('arm','scheme'))
                if (t.exposure<=0).any() or not np.isfinite(t[cols].values).all():
                    raise ValueError('invalid exposure')
                if code!='pub':
                    np.testing.assert_allclose(t.exposure, t.n)
                if code=='raw':
                    sub[arm+'n'] = t.n.rename(arm+'n')
                else:
                    pd.testing.assert_series_equal(t.n, sub[arm+'n'],check_names=False)
                v = t[fields].div(t.exposure,axis=0)
                sub[arm+code] = v.add_prefix(arm+code+'_')
        combined = pd.concat(sub.values(), axis=1)
        cut = min_rand if name=='random' else min_gal
        valid = (combined.An>=cut) & (combined.Bn>=cut)
        parts[name] = combined.loc[valid].reset_index()
    g = parts[tag]
    if half is not None:
        g = g[g.upper==half]
    r = parts['random'].rename(columns=lambda s: s if s in KEYS else 'R'+s)
    p = g.merge(r,on=KEYS[:2],how='inner',validate='many_to_one')
    keep = (p.An+p.Bn).groupby(p.block).transform('sum')>=min_block
    p = p[keep].copy()
    if not len(p) or p.duplicated(KEYS).any() or p.isna().values.any():
        raise ValueError('invalid depth support')
    p['weight'] = 1./(1./p.An+1./p.Bn)
    return p.sort_values(KEYS,ignore_index=True)


def reduce_pairs(p, fields):
    """Fix harmonic overlap across depth and survey-weight conventions."""
    block, i = np.unique(p.block, return_inverse=True)
    w = p.weight.to_numpy()
    mass = np.bincount(i, w)
    def average(prefix):
        x = p[[prefix+'_'+k for k in fields]].values
        out = np.zeros((len(mass),len(fields)))
        np.add.at(out, i, w[:,None]*x)
        return out/mass[:,None]
    arrays = {}
    for arm in ['A','B']:
        g = average(arm+'raw')
        r = average('R'+arm+'raw')
        gw = average(arm+'pub')
        rw = average('R'+arm+'pub')
        mark = average(arm+'mark')
        u = g-r
        v = gw-rw
        arrays[arm] = dict(M=mark,U=u,W=v,local=u+mark,correction=v-u,
                           unit=g,published=gw,random=r,rpublished=rw,
                           rmark=average('R'+arm+'mark'))
    arrays['AB'] = {k: v-arrays['B'][k] for k,v in arrays['A'].items()}
    return block, mass, arrays


def randomized_t(signs, means, q):
    """Recompute each weighted block t under each assignment of geographic signs."""
    k = (q>0).sum(axis=0)
    a = means*q
    y = signs@a
    ss = (a*a).sum(axis=0) - 2*y*(signs@(q*a)) + y*y*(q*q).sum(axis=0)
    if (ss<=0).any() or (k<=2).any():
        raise ValueError('degenerate sign variance')
    return y/np.sqrt(ss*k/(k-1))


def sign_check(tests, sign_data, draws=NUM, seed=SEED):
    key = ['footprint','tag','metric']
    x = pd.concat(sign_data,ignore_index=True)
    d = tests.set_index(key).sort_index()
    m = x.pivot(index='block',columns=key,values='value').loc[:,d.index].fillna(0.)
    q = x.pivot(index='block',columns=key,values='weight').loc[:,d.index].fillna(0.)
    q = (q/q.sum(axis=0)).values
    m = m.values*np.where(d.index.get_level_values('metric')=='M',1.,-1.)
    obs = randomized_t(np.ones((1,len(q))), m, q)[0]
    np.testing.assert_allclose(obs,d.directed_t,rtol=1e-8,atol=1e-10)
    rng = np.random.default_rng(seed)
    rand = []
    for pos in range(0,draws,1024):
        signs = 2*rng.integers(2,size=(min(1024,draws-pos),len(q)),dtype=np.int8)-1
        rand.append(randomized_t(signs,m,q))
    z = np.vstack(rand)
    maximum = z.max(axis=1)
    d['sign_p'] = (1+(z>=obs).sum(axis=0))/(draws+1)
    d['max_p'] = (1+(maximum[:,None]>=obs).sum(axis=0))/(draws+1)
    d['max95'] = np.quantile(maximum,.95)
    d['draws'] = draws
    return d.reset_index()

def families(frame):
    t = frame[(frame.variant=='main') & (frame.width==6) & (frame.arm=='AB')
              & frame.metric.isin(BASE)].copy()
    rows = []
    standard = t[t.field.isin(['mv_low','MV_low'])]
    for family,n,d in [('predicted',8,standard[standard.metric!='W']),
                       ('residual',4,standard[standard.metric=='W']),
                       ('null',12,t[t.field.isin(['diff_low','curl_low'])])]:
        if len(d)!=n or not np.isfinite(d.t).all():
            raise ValueError('wrong depth test family')
        d = d.copy()
        d['family'] = family
        d['test_p'] = d.p
        if family=='predicted':
            d['directed_t'] = d.t*np.where(d.metric=='M',1.,-1.)
            d['test_p'] = student.sf(d.directed_t,d.regions-1)
        d['holm'] = holm(d.test_p.values)
        rows.append(d)
    return pd.concat(rows,ignore_index=True)


def analyze(manifest):
    rows,signs,support,cells = [],[],[],[]
    for foot in rl.FOOT:
        catalog, fields = rl.read(manifest,foot)
        main = rl.CHANNELS[foot][0]
        for name in ['elg','lrg']:
            for variant,options in VARIANTS.items():
                p = matched(catalog,name,fields,**options)
                block,mass,arms = reduce_pairs(p,fields)
                if len(block)<3:
                    raise ValueError('too few cells')
                info = dict(footprint=foot,tag=name,variant=variant)
                w = mass/mass.sum()
                r = p.drop_duplicates(KEYS[:2])
                support.append(dict(**info,regions=len(block),bins=len(p),n_a=p.An.sum(),n_b=p.Bn.sum(),
                              r_a=r.RAn.sum(),r_b=r.RBn.sum(),eff=1./(w@w),max_frac=w.max(),
                              weight=mass.sum()))
                for arm,quantities in arms.items():
                    for metric,x in quantities.items():
                        key = dict(**info,arm=arm,metric=metric)
                        full = variant=='main'
                        delta = arm=='AB'
                        if not full and (not delta or metric not in BASE+['local','correction']):
                            continue
                        y,H,deleted = regions.location(x,mass)
                        use = full and delta and metric in BASE+['local','correction']
                        for v in regions.measure(key,fields,y,H,block,deleted,use):
                            if v['field']!=main and (v['width']!=6 or not full):
                                continue
                            crit = student.ppf(.975,v['regions']-1)
                            rows.append(dict(**v,lo=v['value']-crit*v['se'],hi=v['value']+crit*v['se']))
                        if full and delta:
                            cells.append(pd.DataFrame(x,columns=[k.lower() for k in fields])
                                      .assign(**key,block=block,weight=mass))
                            if metric in ('M','U'):
                                signs.append(pd.DataFrame(dict(block=block,weight=mass,value=x[:,0],
                                                               footprint=foot,tag=name,metric=metric)))
    frame = pd.DataFrame(rows)
    tested = families(frame)
    formal = sign_check(tested[tested.family=='predicted'],signs)
    tests = pd.concat([formal,tested[tested.family!='predicted']],ignore_index=True)
    return frame,tests,pd.DataFrame(support),pd.concat(cells,ignore_index=True)


def main():
    tables = analyze(pd.read_csv(OUT/'random_lensing_manifest.csv'))
    for key,f in zip(['contrasts','tests','support','cells'],tables):
        write_csv(OUT/('depth_'+key+'.csv'),f)
    print(tables[2].query("variant=='main'").to_string(index=False))
    print(tables[1][['footprint','tag','field','metric','value','se','t','holm','max_p']].to_string(index=False))


if __name__=='__main__':
    main()
