"""Z6. Direct stacks on DESI randoms and differences at common geographic support."""
import numpy as np
import pandas as pd
from . import random_lensing as rl,dipole_regions as r
from .compact import write_csv
from .inference import holm

OUT=r.g.OUT


def filtered(d):
    yield 'all',d
    for cap in rl.CAPS:
        yield cap,d[d.cap==cap]
    for tile in (1,2,3):
        yield 'tile'+str(tile),d[d.tile==tile]
    yield 'low_z',d[d.upper==0]
    yield 'high_z',d[d.upper==1]


def stack(data,foot,fields):
    for (tag,part),d in [((k,v),x) for k,t in data.groupby('tag') for v,x in filtered(t)]:
        first=None
        for scheme in rl.SCHEMES:
            tab=d[d.scheme==scheme].groupby('block')[['n','exposure']+fields].sum()
            tab=tab[tab.n>=r.MIN]
            if len(tab)<3:
                continue
            v=tab[fields].values/tab.exposure.values[:,None]
            y,h,j=r.location(v,tab.exposure)
            key=dict(footprint=foot,tag=tag,part=part,n=tab.n.sum(),scheme=scheme)
            yield from r.measure(key,fields,y,h,tab.index,j,
                             geographic=part=='all' and tag=='random')
            if scheme=='unit':
                first=y,h,j,tab.index.values.copy()
            if scheme=='published':
                a,b,c,block=first
                np.testing.assert_array_equal(tab.index.values,block)
                yield from r.measure(dict(key,scheme='change'),fields,y-a,h-b,block,j-c,False)


def compare(data,foot,fields):
    for name in ['lrg','elg']:
        for scheme in rl.SCHEMES:
            d=data[data.scheme==scheme]
            for mode in ['global','tile']:
                keys=['block'] if mode=='global' else ['block','tile']
                cols=['n','exposure']+fields
                a=d[d.tag==name].groupby(keys)[cols].sum()
                b=d[d.tag=='random'].groupby(keys)[cols].sum()
                ix=a.index.intersection(b.index)
                a=a.loc[ix]
                b=b.loc[ix]
                n=a.groupby(level='block').n.sum()
                k=b.groupby(level='block').n.sum()
                blocks=n.index[(n>=r.MIN)&(k>=r.MIN)]
                if mode=='tile':
                    # Standardize the random mean to the galaxy weight in each (region,tile).
                    b.loc[:,fields]=b[fields].values*(a.exposure/b.exposure).values[:,None]
                    b['exposure']=a.exposure
                a=a.groupby(level='block').sum().loc[blocks]
                b=b.groupby(level='block').sum().loc[blocks]
                def info(t):
                    v=t[fields].values/t.exposure.values[:,None]
                    return r.location(v,t.exposure)
                g,h,j=info(a)
                v,x,m=info(b)
                if mode=='tile':
                    np.testing.assert_allclose(b.exposure,a.exposure,rtol=2.e-12)
                meta=dict(footprint=foot,tag=name,n=a.n.sum(),randoms=b.n.sum(),
                          scheme=scheme,adjustment=mode)
                for row in r.measure(meta,fields,g-v,h-x,blocks,j-m,False):
                    l=fields.index(row['field'])
                    yield dict(**row,galaxy=g[l],random=v[l])


def analyze(manifest):
    estimates=[]
    diffs=[]
    cells=[]
    for foot in rl.FOOT:
        d,fields=rl.read(manifest,foot)
        n=d[d.scheme=='unit'].n.sum()
        if n!=manifest.loc[manifest.footprint==foot,'kept'].sum():
            raise ValueError('catalog size')
        for key in rl.CHANNELS[foot]:
            d[key+'_center']=d[key]+d[key+'_ctrl']
            fields.append(key+'_center')
        estimates.extend(stack(d,foot,fields))
        diffs.extend(compare(d,foot,fields))
        u=d[(d.tag=='random')&d.scheme.isin(['unit','published'])]
        v=u.groupby(['block','scheme'])[['n','exposure']+fields].sum().reset_index()
        v=v[v.n>=r.MIN].copy()
        v[fields]=v[fields].values/v.exposure.values[:,None]
        v.columns=[k.lower() if k in fields else k for k in v]
        cells.append(v.assign(footprint=foot))
    a=pd.DataFrame(estimates)
    sub=(a.part=='all')&(a.tag=='random')&(a.width==6)&a.scheme.isin(['unit','published'])
    for family,keys in [('kappa',['mv_low','pol_low','MV_low']),('null',['curl_low','diff_low'])]:
        sel=sub&a.field.isin(keys)
        if sel.sum()!=2*len(keys) or a.p[sel].isna().any():
            raise ValueError('random lensing family')
        a.loc[sel,'family']=family
        a.loc[sel,'holm']=holm(a.p[sel].values)
    return a,pd.DataFrame(diffs),pd.concat(cells,ignore_index=True)


def main():
    a,d,cells=analyze(rl.run())
    write_csv(OUT/'random_lensing.csv',a)
    write_csv(OUT/'random_subtracted.csv',d)
    write_csv(OUT/'random_cells.csv',cells)
    print(a.loc[a.family.notna(),['footprint','n','scheme','field','regions','value','se','t','holm']].to_string(index=False))


if __name__=='__main__':
    main()
